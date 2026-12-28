import contextlib
import csv
import functools
import importlib
import os
import re
import sqlite3
import subprocess
import sys
import tempfile
from datetime import date, datetime, timedelta, timezone as tz
from types import SimpleNamespace
from unittest import mock

import numpy as np
import requests
from astropy.io import fits
from astropy.table import MaskedColumn, Table
from astroquery.exceptions import RemoteServiceError, TimeoutError as AstroqueryTimeout
from astroquery.simbad import conf as simbad_conf
from axes.models import AccessAttempt
from bokeh.util.paths import bokehjs_path
from django.apps import apps
from django.conf import settings
from django.contrib import admin
from django.contrib.auth.models import User
from django.contrib.messages import get_messages
from django.core.exceptions import ImproperlyConfigured, ValidationError
from django.core.paginator import Paginator
from django.db import connection, transaction
from django.db.models import ProtectedError
from django.forms.models import model_to_dict
from django.template.loader import render_to_string
from django.test import RequestFactory, SimpleTestCase, TestCase, override_settings
from django.test.utils import CaptureQueriesContext
from django.urls import resolve, reverse
from django.utils import timezone
from pyvo.dal import DALServiceError
from scipy.signal import lombscargle

from tessEBs import settings as project_settings

from . import backend, geometry, jobs, pipeline, provenances, remote, triage
from .client import client_address
from .models import EB, TIC, Comment, Disposition, DispositionEntry, Ephemeris, EphemerisSource, HistoryEntry, Job, News, Origin, Provenance, Sector, SharedSignal
from .progress import Progress
from .views import SearchResultsView


def make_sector(sector_id):
    return Sector.objects.create(
        sector_id=sector_id, date_start='2018-07-25', date_end='2018-08-22',
        **{f'{p}_{c}': 0.0 for p in ('spacecraft', 'camera1', 'camera2', 'camera3', 'camera4') for c in ('ra', 'dec', 'roll')}
    )


class EBHistoryTests(TestCase):
    @classmethod
    def setUpTestData(cls):
        cls.user = User.objects.create_user('curator', password='x', is_staff=True, is_superuser=True)
        cls.tic = TIC.objects.create(tess_id=123456789)
        cls.origin = Origin.objects.create(name='test')
        source = EphemerisSource.objects.create(model='manual', author='A. Curator')
        cls.eph1 = Ephemeris.objects.create(tic=cls.tic, source=source, bjd0=1000.0, period=1.5)
        cls.eph2 = Ephemeris.objects.create(tic=cls.tic, source=source, bjd0=1000.1, period=3.0)
        cls.eb = EB(tic=cls.tic, disposition=Disposition.CONFIRMED, ephemeris=cls.eph1)
        cls.eb.save()
        cls.eb.origin.add(cls.origin)
        cls.eb2 = EB(tic=cls.tic, signal_id=2)
        cls.eb2.save()
        cls.other_eb = EB(tic=TIC.objects.create(tess_id=987654321), disposition=Disposition.CONFIRMED)
        cls.other_eb.save()

    def test_add_history(self):
        self.eb.add_history('first')
        self.eb.add_history('second', username='curator')
        entries = list(self.eb.history.all())
        self.assertEqual([e.description for e in entries], ['first', 'second'])
        self.assertIsNone(entries[0].username)
        self.assertEqual(entries[1].username, 'curator')

    def test_record_shares_one_entry_between_ebs(self):
        entry = HistoryEntry.bulk_add('Gaia DR3 designation added from exofop table', EB.objects.all(), username='curator')
        self.assertEqual(HistoryEntry.objects.count(), 1)
        self.assertEqual(set(entry.eb_history.all()), {self.eb, self.eb2, self.other_eb})
        self.assertEqual(list(self.other_eb.history.all()), [entry])

    def test_record_needs_an_eb(self):
        with self.assertRaises(ValueError):
            HistoryEntry.bulk_add('nothing to apply to', EB.objects.none())
        self.assertFalse(HistoryEntry.objects.exists())

    def test_shared_entry_survives_eb_deletion(self):
        entry = HistoryEntry.bulk_add('shared', [self.eb, self.eb2])
        self.eb2.delete()
        self.assertEqual(list(entry.eb_history.all()), [self.eb])

    def details(self, path):
        response = self.client.get(path)
        return response, [eb.signal_id for eb in response.context['list_of_ebs']], response.context['signal_id']

    def test_details_page_hides_a_signal_outside_the_catalog(self):
        self.eb2.add_history('second signal found')
        response, shown, plotted = self.details('/0123456789')
        self.assertEqual((shown, plotted), ([1], 1))
        self.assertContains(response, '1 other signal of this TIC is not in the catalog.')
        self.assertContains(response, '<a href="/123456789?signals=all">')
        self.assertNotContains(response, 'second signal found')

        # unless all signals are asked for, or that one is:
        for path, signal_id in (('/123456789?signals=all', 1), ('/0123456789.02', 2)):
            with self.subTest(path=path):
                response, shown, plotted = self.details(path)
                self.assertEqual((shown, plotted), ([1, 2], signal_id))
                self.assertNotContains(response, 'not in the catalog')
                self.assertContains(response, 'second signal found')

    def test_details_page_plots_the_signal_in_the_catalog(self):
        EB.objects.filter(pk=self.eb.pk).update(disposition=Disposition.CANDIDATE)
        EB.objects.filter(pk=self.eb2.pk).update(disposition=Disposition.CONFIRMED)
        self.assertEqual(self.details('/0123456789')[1:], ([2], 2))

    def test_details_page_shows_sectors_as_ranges(self):
        for first, last in ((14, 26), (40, 41), (47, 60), (73, 86), (90, 90)):
            self.tic.sectors.add(*(make_sector(s) for s in range(first, last + 1)))
        self.assertContains(self.client.get(f'/{self.tic.tess_id}'), '<td> 14-26, 40-41, 47-60, 73-86, 90 </td>')

    def test_details_page_of_a_tic_without_signals_in_the_catalog(self):
        EB.objects.filter(tic=self.tic).update(disposition=Disposition.CANDIDATE)
        response, shown, plotted = self.details('/0123456789')
        self.assertEqual((shown, plotted), ([1, 2], 1))
        self.assertNotContains(response, 'not in the catalog')

    def test_triage_ephemeris_change_is_recorded(self):
        self.client.force_login(self.user)
        url = reverse('triage_api', kwargs={'tess_id': self.tic.tess_id})

        self.client.post(url, {'action': 'ephemeris', 'ephemeris': self.eph2.pk, 'eb': self.eb.pk})
        entry = self.eb.history.get()
        self.assertEqual(entry.username, 'curator')
        self.assertIn(f'{self.eph1} (A. Curator (manual)) -> {self.eph2}', entry.description)

        # applying the ephemeris that is already in the catalog is not a change:
        self.client.post(url, {'action': 'ephemeris', 'ephemeris': self.eph2.pk, 'eb': self.eb.pk})
        self.assertEqual(self.eb.history.count(), 1)

    def test_triage_applies_ephemeris_shared_with_another_eb(self):
        self.client.force_login(self.user)
        url = reverse('triage_api', kwargs={'tess_id': self.tic.tess_id})

        # eph1 is already applied to self.eb; applying it to eb2 as well leaves self.eb as it was:
        self.client.post(url, {'action': 'ephemeris', 'ephemeris': self.eph1.pk, 'eb': self.eb2.pk})
        self.eb.refresh_from_db()
        self.eb2.refresh_from_db()
        self.assertEqual(self.eb.ephemeris, self.eph1)
        self.assertEqual(self.eb2.ephemeris, self.eph1)
        self.assertFalse(self.eb.history.exists())
        self.assertIn(f'none -> {self.eph1}', self.eb2.history.get().description)

    def test_blended_ebs_share_an_ephemeris(self):
        # the same signal in another (blended) source:
        self.other_eb.ephemeris = self.eph1
        self.other_eb.save()
        self.assertEqual(set(self.eph1.ebs.all()), {self.eb, self.other_eb})

        # removing the shared ephemeris unlinks it from every EB:
        self.eph1.delete()
        self.eb.refresh_from_db()
        self.other_eb.refresh_from_db()
        self.assertIsNone(self.eb.ephemeris)
        self.assertIsNone(self.other_eb.ephemeris)

    def _admin_edit(self, **changes):
        model_admin = admin.site._registry[EB]
        request = RequestFactory().post('/')
        request.user = self.user
        form_class = model_admin.get_form(request, self.eb, change=True)

        # reproduce what the change form would submit, then apply the changes:
        data = {}
        for name, value in model_to_dict(self.eb, fields=form_class.base_fields).items():
            if isinstance(value, list):
                data[name] = [v.pk for v in value]
            elif value is None:
                data[name] = ''
            elif value is not False:  # unchecked checkboxes are not submitted
                data[name] = value
        data.update(changes)

        form = form_class(data, instance=self.eb)
        self.assertTrue(form.is_valid(), form.errors)
        obj = form.save(commit=False)
        model_admin.save_model(request, obj, form, change=True)
        form.save_m2m()

    def test_admin_change_is_recorded(self):
        other = Origin.objects.create(name='other')
        self._admin_edit(heartbeat='on', source='FFI', origin=[self.origin.pk, other.pk])

        entry = self.eb.history.get()
        self.assertEqual(entry.username, 'curator')
        self.assertIn('heartbeat: False -> True', entry.description)
        self.assertIn('source: LCF -> FFI', entry.description)
        self.assertIn('origin: test -> test, other', entry.description)

    def test_admin_change_page_shows_history(self):
        self.eb.add_history('period doubled', username='curator')
        HistoryEntry.bulk_add('entry of another EB', [self.eb2])
        self.client.force_login(self.user)
        response = self.client.get(reverse('admin:catalog_eb_change', args=[self.eb.pk]))
        self.assertContains(response, 'period doubled')
        self.assertNotContains(response, 'entry of another EB')  # history is not offered as an editable field

    def test_admin_pages_do_not_list_every_tic_and_ephemeris(self):
        self.client.force_login(self.user)
        comment = Comment.objects.create(author='curator', timestamp=timezone.now(), tic=self.tic, eb=self.eb, ephem=self.eph1)
        for name, pk in (('eb', self.eb.pk), ('ephemeris', self.eph1.pk), ('comment', comment.pk), ('tic', self.tic.pk)):
            for url in (reverse(f'admin:catalog_{name}_change', args=[pk]), reverse(f'admin:catalog_{name}_add')):
                with self.subTest(url=url):
                    response = self.client.get(url)
                    self.assertEqual(response.status_code, 200)
                    self.assertNotContains(response, '987654321')
        # the TIC and ephemeris that the EB has are selected:
        response = self.client.get(reverse('admin:catalog_eb_change', args=[self.eb.pk]))
        for selected in (self.tic, self.eph1):
            self.assertContains(response, f'<option value="{selected.pk}" selected>{selected}</option>', html=True)

    def test_admin_looks_up_ephemerides_by_tess_id(self):
        self.client.force_login(self.user)
        for field, found in (('ephemeris', [self.eph1, self.eph2]), ('tic', [self.tic])):
            with self.subTest(field=field):
                response = self.client.get(reverse('admin:autocomplete'), {'app_label': 'catalog', 'model_name': 'eb', 'field_name': field, 'term': '12345'})
                self.assertEqual({result['text'] for result in response.json()['results']}, {str(obj) for obj in found})

    def test_admin_refuses_a_period_that_is_not_positive(self):
        for period in (0, -0.0159, float('inf'), float('nan')):
            with self.subTest(period=period), self.assertRaisesMessage(ValidationError, 'The period must be a positive number.'):
                Ephemeris(tic=self.tic, source=self.eph1.source, bjd0=1000.0, period=period).full_clean()
        for period in (1e-3, None):  # it can be unknown
            Ephemeris(tic=self.tic, source=self.eph1.source, bjd0=1000.0, period=period, triage_username='curator').full_clean()

    def test_admin_save_without_changes_is_not_recorded(self):
        self._admin_edit()
        self.assertFalse(self.eb.history.exists())

    def test_details_page_shows_the_history_of_each_signal(self):
        self.eb.add_history('period doubled', username='curator')
        HistoryEntry.bulk_add('Gaia DR3 designation added', EB.objects.all())
        url = reverse('details', kwargs={'tess_id': self.tic.tess_id}) + '?signals=all'

        def dialogs(response):
            """What the history dialog of each signal says."""
            html = response.content.decode()
            return dict(re.findall(r'<dialog id="history-(\d+)"(.*?)</dialog>', html, flags=re.DOTALL))

        response = self.client.get(url)
        self.assertContains(response, "getElementById('history-1').showModal()\">2 entries</button>")
        self.assertContains(response, "getElementById('history-2').showModal()\">1 entry</button>")
        shown = dialogs(response)
        self.assertEqual(set(shown), {'1', '2'})
        self.assertLess(shown['1'].index('period doubled'), shown['1'].index('Gaia DR3 designation added'))  # oldest first
        self.assertNotIn('period doubled', shown['2'])
        self.assertIn('Gaia DR3 designation added', shown['2'])
        self.assertNotContains(response, 'curator')  # usernames are only shown to logged-in users

        self.client.force_login(self.user)
        self.assertIn('curator', dialogs(self.client.get(url))['1'])

    def test_details_page_of_a_signal_without_history(self):
        response = self.client.get(reverse('details', kwargs={'tess_id': self.tic.tess_id}))
        self.assertContains(response, 'Changes made to this signal')
        self.assertNotContains(response, 'id="history-')

    def test_details_page_reads_all_histories_at_once(self):
        def queries():
            with CaptureQueriesContext(connection) as captured:
                self.client.get(reverse('details', kwargs={'tess_id': self.tic.tess_id}) + '?signals=all')
            return len(captured)

        HistoryEntry.bulk_add('shared', [self.eb, self.eb2])
        before = queries()
        EB(tic=self.tic, signal_id=3, ephemeris=self.eph2).save()
        EB.objects.get(signal_id=3).add_history('third signal found')
        self.assertLessEqual(queries() - before, 1)  # the new signal's ephemeris


class EBIngestTests(TestCase):
    @classmethod
    def setUpTestData(cls):
        cls.tic = TIC.objects.create(tess_id=123456789)
        cls.origin = Origin.objects.create(name='test')
        cls.source = EphemerisSource.objects.create(model='manual', author='A. Curator')

    def _ephemeris(self, period):
        return Ephemeris.objects.create(tic=self.tic, source=self.source, bjd0=1000.0, period=period)

    def _ingest(self, period=None, **kwargs):
        eb = EB(tic=self.tic, ephemeris=self._ephemeris(period) if period else None)
        eb.save(origin=self.origin, **kwargs)
        return eb

    def test_first_eb_is_signal_1(self):
        eb = self._ingest()
        self.assertEqual(eb.signal_id, 1)
        self.assertEqual(list(eb.origin.all()), [self.origin])

    def test_period_fills_in_eb_without_period(self):
        existing = EB(tic=self.tic, disposition=Disposition.CONFIRMED, heartbeat=True)
        existing.save()

        eb = self._ingest(period=1.5)
        self.assertEqual(EB.objects.count(), 1)
        self.assertEqual(eb.pk, existing.pk)  # the caller holds the updated EB
        existing.refresh_from_db()
        self.assertEqual(existing.signal_id, 1)
        self.assertEqual(existing.ephemeris.period, 1.5)
        self.assertTrue(existing.in_catalog)  # curated fields are kept
        self.assertTrue(existing.heartbeat)
        self.assertEqual(list(existing.origin.all()), [self.origin])
        self.assertIn('ephemeris filled in on ingest: none ->', existing.history.get().description)

    def test_duplicate_period_is_refused_before_filling_in(self):
        EB(tic=self.tic, disposition=Disposition.CONFIRMED).save()
        EB(tic=self.tic, signal_id=2, disposition=Disposition.CONFIRMED, ephemeris=self._ephemeris(1.5)).save()

        eb = self._ingest(period=1.5 + 1e-4)
        self.assertIsNone(eb.pk)
        self.assertIsNone(EB.objects.get(signal_id=1).ephemeris)

    def test_eb_without_period_is_refused_for_known_tic(self):
        self._ingest()
        eb = self._ingest()
        self.assertIsNone(eb.pk)
        self.assertEqual(EB.objects.count(), 1)

    def test_new_signal_is_numbered_after_highest(self):
        EB(tic=self.tic, disposition=Disposition.CONFIRMED, ephemeris=self._ephemeris(1.5)).save()
        EB(tic=self.tic, signal_id=3, disposition=Disposition.CONFIRMED, ephemeris=self._ephemeris(3.0)).save()  # signal 2 was deleted

        eb = self._ingest(period=5.0)
        self.assertEqual(eb.signal_id, 4)

    def test_sectors_go_to_the_tic(self):
        sectors = [make_sector(sector_id) for sector_id in (1, 2, 3)]
        self._ingest(period=1.5, sectors=sectors[:1])  # the first signal
        self._ingest(period=5.0, sectors=sectors[:2])  # another one
        self.assertEqual(set(self.tic.sectors.all()), set(sectors[:2]))
        self._ingest(period=1.5 + 1e-4, sectors=sectors)  # refused: a duplicate
        self.assertEqual(set(self.tic.sectors.all()), set(sectors[:2]))

    def test_force_adding_adds_new_signal(self):
        existing = EB(tic=self.tic, disposition=Disposition.CONFIRMED)
        existing.save()

        eb = self._ingest(period=1.5, force_adding=True)
        self.assertEqual(eb.signal_id, 2)
        existing.refresh_from_db()
        self.assertIsNone(existing.ephemeris)

    def test_saved_eb_is_updated_in_place(self):
        eb = self._ingest(period=1.5)
        other = Origin.objects.create(name='other')
        eb.save(origin=other)
        self.assertEqual(eb.signal_id, 1)
        self.assertEqual(set(eb.origin.all()), {self.origin, other})

    def test_objects_create_skips_ingest_checks(self):
        self._ingest(period=1.5)
        eb = EB.objects.create(tic=self.tic, signal_id=2, disposition=Disposition.CONFIRMED)
        self.assertEqual(EB.objects.get(pk=eb.pk).signal_id, 2)


def simbad_mirrors(*results):
    """Makes the SIMBAD mirrors, in astroquery's order, return or raise the given results."""
    return mock.patch.dict(backend._simbad_mirrors, {
        server: mock.Mock(**{'query_objectids.side_effect': [result]})
        for server, result in zip(simbad_conf.servers_list, results)
    })


SIMBAD_DOWN = backend.ServiceUnavailable('SIMBAD', {'simbad.cds.unistra.fr': 'not found', 'simbad.harvard.edu': 'timed out'})


class SimbadLookupTests(SimpleTestCase):
    def test_cross_ids_are_parsed(self):
        cross_ids = backend.parse_cross_ids([
            'TIC 123456789', 'ASAS J135715-5255.4', 'KIC  10001167', 'Gaia DR3 1234567890123', 'Gaia DR2 999',
        ])
        self.assertEqual(cross_ids, {'asas_id': '135715-5255.4', 'kepler_id': 10001167, 'gaia_dr3_id': 1234567890123})

    def test_asas_sn_names_are_not_asas(self):
        self.assertIsNone(backend.parse_cross_ids(['ASASSN-V J065800.93-002233.5'])['asas_id'])

    def test_every_mirror_has_a_timeout(self):
        self.assertEqual(list(backend._simbad_mirrors), simbad_conf.servers_list)
        for server, client in backend._simbad_mirrors.items():
            self.assertEqual(client.server, server)
            self.assertEqual(client._session.get_adapter(f'https://{server}').timeout, settings.SIMBAD_TIMEOUT)

    def test_second_mirror_is_tried_when_first_is_down(self):
        with simbad_mirrors(DALServiceError('not found'), Table({'id': ['TIC 123456789', 'KIC  10001167 ']})):
            self.assertEqual(backend.query_simbad_ids(123456789), ['TIC 123456789', 'KIC  10001167'])

    def test_all_mirrors_down(self):
        with simbad_mirrors(DALServiceError('not found'), requests.Timeout('read timed out')):
            with self.assertRaises(backend.ServiceUnavailable) as raised, self.assertLogs('catalog.backend', 'WARNING'):
                backend.query_simbad_ids(123456789)
        self.assertEqual(str(raised.exception), str(SIMBAD_DOWN))
        self.assertEqual(str(raised.exception), 'SIMBAD is not responding at simbad.cds.unistra.fr and simbad.harvard.edu')


class DownloadMetaTests(SimpleTestCase):
    """download_meta() with MAST answering, and the crossmatch and SIMBAD as each test sets them up."""

    def setUp(self):
        mast_entry = Table({
            'ra': [1.0], 'dec': [2.0], 'gallong': [3.0], 'gallat': [4.0], 'Tmag': [10.0], 'Teff': [5000.0],
            'logg': [4.0], 'MH': [np.nan], 'pmRA': [5.0], 'pmDEC': [6.0], 'GAIA': ['999'], 'KIC': [7],
        })
        for client, method, value in (
            (backend._mast_catalogs, 'query_criteria', mast_entry),
            (backend._mast_tesscut, 'get_sectors', Table({'sector': [1]})),
            (backend._mast_observations, 'query_criteria', Table({'provenance_name': ['SPOC']})),
        ):
            self.enterContext(mock.patch.object(client, method, return_value=value))
        self.enterContext(mock.patch.object(remote.time, 'sleep'))

        # a crossmatch that only knows TIC 123456789:
        xmatch = os.path.join(self.enterContext(tempfile.TemporaryDirectory()), 'tic_gaia.sqlite')
        with sqlite3.connect(xmatch) as con:
            con.execute('CREATE TABLE tic_gaia (tess_id INTEGER PRIMARY KEY, gaia_dr2_id INTEGER, gaia_dr3_id INTEGER)')
            con.execute('INSERT INTO tic_gaia VALUES (123456789, 999, 111)')
        con.close()
        self.enterContext(override_settings(TIC_GAIA_XMATCH=xmatch))

    def simbad(self, result):
        return mock.patch.object(backend, 'query_simbad_ids', side_effect=[result])

    def test_crossmatch_lookup(self):
        self.assertEqual(backend.tic_gaia_dr3_id(123456789), 111)
        self.assertIsNone(backend.tic_gaia_dr3_id(5))

    def test_sectors_are_looked_up_at_the_tic_coordinates(self):
        with self.simbad([]):
            backend.download_meta(123456789)
        (_, kwargs), = backend._mast_tesscut.get_sectors.call_args_list
        self.assertEqual(list(kwargs), ['coordinates'])  # no objectname, so no name-resolver request
        self.assertEqual((kwargs['coordinates'].ra.deg, kwargs['coordinates'].dec.deg), (1.0, 2.0))

    def test_crossmatch_dr3_id_wins_over_simbad(self):
        with self.simbad(['TIC 123456789', 'Gaia DR3 222', 'KIC 5']):
            meta = backend.download_meta(123456789)
        self.assertEqual((meta['gaia_id'], meta['gaia_dr3_id'], meta['kepler_id'], meta['abun']), (999, 111, 5, None))
        self.assertEqual(meta['warnings'], [])

    def test_simbad_dr3_id_when_crossmatch_has_none(self):
        with self.simbad(['TIC 5', 'Gaia DR3 222']):
            self.assertEqual(backend.download_meta(5)['gaia_dr3_id'], 222)

    def test_simbad_down(self):
        with self.simbad(SIMBAD_DOWN):
            meta = backend.download_meta(123456789)
        self.assertEqual((meta['gaia_dr3_id'], meta['kepler_id'], meta['asas_id']), (111, 7, None))
        self.assertEqual(meta['warnings'], [
            'SIMBAD is not responding at simbad.cds.unistra.fr and simbad.harvard.edu, '
            'so the ASAS designation could not be looked up; please try again later.'
        ])

        with self.simbad(SIMBAD_DOWN):
            self.assertIn('the ASAS and Gaia DR3 designations', backend.download_meta(5)['warnings'][0])

    def test_simbad_down_and_no_kic_at_mast(self):
        entry = backend._mast_catalogs.query_criteria.return_value
        entry['KIC'] = MaskedColumn([7], mask=[True])  # not in the KIC
        with self.simbad(SIMBAD_DOWN):
            meta = backend.download_meta(123456789)
        self.assertIsNone(meta['kepler_id'])
        self.assertIn('so the ASAS designation could', meta['warnings'][0])

        entry.remove_column('KIC')  # an overloaded MAST
        with self.simbad(SIMBAD_DOWN):
            self.assertIn('the ASAS, KIC and Gaia DR3 designations', backend.download_meta(5)['warnings'][0])

    def test_mast_portal_timeout(self):
        # astroquery raises its own TimeoutError when MAST keeps a catalog query pending:
        backend._mast_catalogs.query_criteria.side_effect = AstroqueryTimeout('Timeout limit of 60 exceeded.')
        with self.assertRaises(backend.ServiceUnavailable), self.assertLogs('catalog', 'WARNING'):
            backend.download_meta(123456789)
        self.assertEqual(backend._mast_catalogs.query_criteria.call_count, settings.MAST_ATTEMPTS)

    def test_a_lookup_that_mast_fails_is_tried_again(self):
        for lookup in (backend._mast_catalogs.query_criteria, backend._mast_tesscut.get_sectors, backend._mast_observations.query_criteria):
            lookup.side_effect = [RemoteServiceError('Request failed.'), mock.DEFAULT]
        progress = mock.Mock(spec=Progress)
        with self.simbad([]), self.assertLogs('catalog.remote', 'WARNING'):
            meta = backend.download_meta(123456789, progress=progress)
        self.assertEqual((meta['Tmag'], meta['sectors'], meta['provenances']), (10.0, [1], ['SPOC']))
        self.assertEqual(progress.note.call_args_list, [mock.call('warning', f'MAST did not {task} (Request failed.); trying again.') for task in (
            'look up the TIC', 'find the sectors', 'list the light curve provenances',
        )])

    def test_columns_left_out_of_the_answer_are_none_and_named(self):
        # an overloaded MAST has answered with columns left out:
        backend._mast_catalogs.query_criteria.return_value.remove_columns(['MH', 'Teff'])
        with self.simbad([]), self.assertLogs('catalog.backend', 'WARNING'):
            meta = backend.download_meta(123456789)
        self.assertEqual((meta['abun'], meta['teff'], meta['Tmag'], meta['gaia_id']), (None, None, 10.0, 999))
        self.assertEqual(meta['warnings'], ['MAST left Teff, MH out of its answer, so they were not updated; please try again later.'])

        backend._mast_catalogs.query_criteria.return_value.remove_column('GAIA')
        with self.simbad([]), self.assertLogs('catalog.backend', 'WARNING'):
            meta = backend.download_meta(123456789)
        self.assertIsNone(meta['gaia_id'])
        self.assertIn('MAST left Teff, MH, GAIA out of its answer', meta['warnings'][0])

    def test_masked_and_empty_values_are_none(self):
        entry = backend._mast_catalogs.query_criteria.return_value
        entry['Tmag'] = MaskedColumn([10.0], mask=[True])
        entry['GAIA'] = MaskedColumn(['999'], mask=[True])
        with self.simbad([]):
            meta = backend.download_meta(123456789)
        self.assertEqual((meta['Tmag'], meta['gaia_id'], meta['abun'], meta['logg']), (None, None, None, 4.0))
        self.assertEqual(meta['warnings'], [])

        entry['GAIA'] = ['']
        with self.simbad([]):
            self.assertIsNone(backend.download_meta(123456789)['gaia_id'])

    def test_an_answer_without_coordinates_counts_as_mast_not_answering(self):
        backend._mast_catalogs.query_criteria.return_value.remove_column('dec')
        with self.assertRaises(backend.ServiceUnavailable), self.assertLogs('catalog.backend', 'WARNING'):
            backend.download_meta(123456789)
        backend._mast_tesscut.get_sectors.assert_not_called()

    def test_unreadable_crossmatch_falls_back_to_simbad(self):
        with override_settings(TIC_GAIA_XMATCH='/nonexistent/tic_gaia.sqlite'), self.simbad(['Gaia DR3 222']):
            with self.assertLogs('catalog.backend', 'WARNING'):
                self.assertEqual(backend.download_meta(123456789)['gaia_dr3_id'], 222)


def meta(**values):
    """What backend.download_meta() returns for a TIC, with nothing found unless given."""
    result = dict.fromkeys(
        ('ra', 'dec', 'glon', 'glat', 'Tmag', 'teff', 'logg', 'abun', 'pmra', 'pmdec',
         'gaia_id', 'asas_id', 'kepler_id', 'gaia_dr3_id')
    )
    result.update(status='success', sectors=[], provenances=[], warnings=[])
    result.update(values)
    return result


class TICUpdateMetaTests(TestCase):
    @classmethod
    def setUpTestData(cls):
        cls.user = User.objects.create_user('curator', password='x', is_staff=True)
        cls.tic = TIC.objects.create(tess_id=123456789, Tmag=10.0, asas_id='135715-5255.4', kepler_id=10001167)
        cls.eb = EB(tic=cls.tic, disposition=Disposition.CONFIRMED)
        cls.eb.save()
        cls.sector = make_sector(1)
        cls.tic.sectors.add(cls.sector)

    @mock.patch('catalog.backend.download_meta')
    def test_refresh_updates_stored_tic(self, download_meta):
        download_meta.return_value = meta(Tmag=10.5, gaia_dr3_id=42, kepler_id=10001167, provenances=['SPOC'])
        tic, changes, warnings = TIC.update_meta(self.tic.tess_id)

        self.assertEqual(changes, ['Tmag: 10.0 -> 10.5', 'gaia_dr3_id: none -> 42', 'provenances added: SPOC'])
        self.assertEqual(warnings, [])
        tic.refresh_from_db()
        self.assertEqual(tic.Tmag, 10.5)
        self.assertEqual(tic.gaia_dr3_id, 42)
        self.assertEqual(tic.asas_id, '135715-5255.4')  # not found this time, so kept
        self.assertEqual(list(tic.provenances.values_list('name', flat=True)), ['SPOC'])

        entry = self.eb.history.get()
        self.assertIsNone(entry.username)
        self.assertEqual(entry.description, 'metadata refreshed: Tmag: 10.0 -> 10.5; gaia_dr3_id: none -> 42; provenances added: SPOC')

        # a second refresh finds nothing new, so nothing is recorded:
        self.assertEqual(TIC.update_meta(self.tic.tess_id)[1], [])
        self.assertEqual(self.eb.history.count(), 1)
        self.assertEqual(Provenance.objects.count(), 1)

    @mock.patch('catalog.backend.download_meta')
    def test_sectors_missing_from_the_sector_table_are_skipped(self, download_meta):
        make_sector(2)
        download_meta.return_value = meta(sectors=[1, 2, 97, 104])
        _, changes, warnings = TIC.update_meta(self.tic.tess_id)

        self.assertEqual(changes, ['sectors added: 2'])
        self.assertEqual(warnings, ['The sector table does not have sectors 97, 104 yet, so this TIC was not linked to them.'])
        self.assertEqual(sorted(self.tic.sectors.values_list('sector_id', flat=True)), [1, 2])

    @mock.patch('catalog.backend.download_meta')
    def test_provenances_the_site_cannot_read_are_skipped(self, download_meta):
        found = ['XYZ-HLSP', 'SPOC', 'ABC-HLSP']
        download_meta.return_value = meta(provenances=found)
        _, changes, warnings = TIC.update_meta(self.tic.tess_id)

        self.assertEqual(changes, ['provenances added: SPOC'])
        self.assertEqual(warnings, ['The site has no reader for the ABC-HLSP, XYZ-HLSP provenances yet, so this TIC is not linked to them.'])
        self.assertEqual(list(self.tic.provenances.values_list('name', flat=True)), ['SPOC'])
        self.assertFalse(Provenance.objects.filter(name__in=['ABC-HLSP', 'XYZ-HLSP']).exists())

        # a new TIC is not linked to them either:
        download_meta.return_value = meta(provenances=found)
        tic, _, warnings = TIC.update_meta(111)
        self.assertEqual(list(tic.provenances.values_list('name', flat=True)), ['SPOC'])
        self.assertEqual(len(warnings), 1)

    @mock.patch('catalog.backend.download_meta')
    def test_links_to_provenances_the_site_cannot_read_are_removed(self, download_meta):
        # as older versions made them:
        self.tic.provenances.add(
            Provenance.objects.create(name='SPOC'),
            Provenance.objects.create(name='ABC-HLSP'),
        )
        download_meta.return_value = meta(provenances=['SPOC', 'ABC-HLSP'])
        _, changes, warnings = TIC.update_meta(self.tic.tess_id)

        self.assertEqual(changes, ['provenances removed: ABC-HLSP'])
        self.assertEqual(warnings, ['The site has no reader for the ABC-HLSP provenance yet, so this TIC is not linked to it.'])
        self.assertEqual(list(self.tic.provenances.values_list('name', flat=True)), ['SPOC'])
        self.assertEqual(self.eb.history.get().description, 'metadata refreshed: provenances removed: ABC-HLSP')

        # a second refresh finds nothing to change:
        download_meta.return_value = meta(provenances=['SPOC', 'ABC-HLSP'])
        self.assertEqual(TIC.update_meta(self.tic.tess_id)[1], [])

    @mock.patch('catalog.backend.download_meta')
    def test_new_tic_is_added(self, download_meta):
        download_meta.return_value = meta(Tmag=12.0, sectors=[1], provenances=['QLP'])
        tic, changes, _ = TIC.update_meta(111)
        self.assertEqual(changes, ['added'])
        self.assertEqual(tic.Tmag, 12.0)
        self.assertEqual(list(tic.sectors.all()), [self.sector])
        self.assertEqual(list(tic.provenances.values_list('name', flat=True)), ['QLP'])

    @mock.patch('catalog.backend.download_meta')
    def test_refresh_button_reports_changes_and_warnings(self, download_meta):
        warning = 'SIMBAD is not responding at simbad.cds.unistra.fr and simbad.harvard.edu, so ...'
        download_meta.return_value = meta(Tmag=10.5, warnings=[warning])
        self.client.force_login(self.user)

        # without a Referer header, the details page of the TIC is shown:
        response = self.client.post(reverse('add_or_update_tic'), {'tess_id': self.tic.tess_id}, follow=True)
        self.assertEqual(response.redirect_chain, [(reverse('details', kwargs={'tess_id': self.tic.tess_id}), 302)])
        self.assertContains(response, 'class="message message-success">TIC 123456789: Tmag: 10.0 -&gt; 10.5.')
        self.assertContains(response, 'class="message message-warning">SIMBAD is not responding')

    @mock.patch('catalog.backend.download_meta')
    def test_refresh_button_when_mast_is_down(self, download_meta):
        download_meta.side_effect = backend.ServiceUnavailable('MAST', {'mast.stsci.edu': 'read timed out'})
        self.client.force_login(self.user)
        details = reverse('details', kwargs={'tess_id': self.tic.tess_id})

        response = self.client.post(reverse('add_or_update_tic'), {'tess_id': self.tic.tess_id}, HTTP_REFERER=f'http://testserver{details}', follow=True)
        self.assertEqual(response.redirect_chain, [(f'http://testserver{details}', 302)])
        self.assertContains(response, 'class="message message-error">MAST is not responding at mast.stsci.edu, so nothing was changed; please try again later.')
        self.tic.refresh_from_db()
        self.assertEqual(self.tic.Tmag, 10.0)

    def test_referer_of_another_site_is_not_followed(self):
        self.client.force_login(self.user)
        with mock.patch('catalog.backend.download_meta', return_value=meta()):
            response = self.client.post(reverse('add_or_update_tic'), {'tess_id': self.tic.tess_id}, HTTP_REFERER='https://example.com/')
        self.assertRedirects(response, reverse('details', kwargs={'tess_id': self.tic.tess_id}), fetch_redirect_response=False)


class FromMastTests(SimpleTestCase):
    """TIC.from_mast, with the metadata lookup and the syndication mocked."""

    def from_mast(self, **kwargs):
        tic = mock.Mock()
        with mock.patch.object(TIC, 'update_meta', return_value=(tic, [], [])):
            self.assertIs(TIC.from_mast(123456789, **kwargs), tic)
        return tic

    def test_periodograms_are_not_recomputed_by_default(self):
        tic = self.from_mast()
        tic.syndicate_data.assert_called_once_with(force_overwrite=False)
        tic.attach_spds_to_data.assert_called_once_with(force_overwrite=False)

    def test_overwriting_recomputes_the_periodograms(self):
        tic = self.from_mast(overwrite_static_files=True)
        tic.syndicate_data.assert_called_once_with(force_overwrite=True)
        tic.attach_spds_to_data.assert_called_once_with(force_overwrite=True)


class SearchTests(TestCase):
    @classmethod
    def setUpTestData(cls):
        source = EphemerisSource.objects.create(model='manual', author='A. Curator')
        sectors = {sector_id: make_sector(sector_id) for sector_id in (1, 2, 3, 97)}
        # TESS ID, Tmag, periods, sectors the TIC was observed in:
        for tess_id, Tmag, periods, observed in (
            (91961, 9.0, (1.5, 3.0), (97, 1, 2)),
            (191961, 8.0, (2.0,), (3,)),
            (919610, 8.0, (2.5,), ()),
            (5, 7.0, (4.0,), (2,)),
        ):
            tic = TIC.objects.create(tess_id=tess_id, Tmag=Tmag)
            for sector_id in observed:  # one by one, so that they are stored in this order
                tic.sectors.add(sectors[sector_id])
            for signal_id, period in enumerate(periods, start=1):
                ephemeris = Ephemeris.objects.create(tic=tic, source=source, bjd0=1000.0, period=period)
                EB.objects.create(tic=tic, signal_id=signal_id, disposition=Disposition.CONFIRMED, ephemeris=ephemeris)

    def search(self, **params):
        response = self.client.get(reverse('search_results'), params)
        self.assertEqual(response.status_code, 200)
        return response, [(eb.tic.tess_id, eb.signal_id) for eb in response.context['page_of_EBs']]

    def test_signal_links_resolve_to_the_signal(self):
        self.assertEqual(resolve('/0000091961.02').kwargs, {'tess_id': 91961, 'signal_id': 2})
        self.assertEqual(resolve('/0000091961.TESS-SPOC').kwargs, {'tess_id': 91961, 'provenance_name': 'TESS-SPOC'})
        self.assertEqual(resolve('/0000091961.TESS-SPOC.02').kwargs, {'tess_id': 91961, 'provenance_name': 'TESS-SPOC', 'signal_id': 2})

    def test_quick_search_by_displayed_or_prefixed_id(self):
        for query in ('91961', '0000091961', 'TIC 0000091961', ' tic91961 '):
            with self.subTest(query=query):
                _, found = self.search(tic=query)
                self.assertEqual(found, [(91961, 1), (91961, 2), (191961, 1), (919610, 1)])

    def test_quick_search_hides_a_signal_outside_the_catalog_next_to_one_in_it(self):
        EB.objects.filter(tic__tess_id=91961, signal_id=1).update(disposition=Disposition.CANDIDATE)
        EB.objects.filter(tic__tess_id=191961).update(disposition=Disposition.CANDIDATE)  # the only signal of its TIC
        self.assertEqual(self.search(tic='91961')[1], [(91961, 2), (191961, 1), (919610, 1)])

    def test_quick_search_shows_the_ephemeris(self):
        response, _ = self.search(tic='5')
        self.assertContains(response, '<th>t0 [BJD]</th>')
        self.assertContains(response, '<th>P0 [days]</th>')
        self.assertContains(response, '4.0000000')

    def test_ordering(self):
        _, found = self.search(order_by='tic__Tmag', then_order_by='none')
        self.assertEqual(found, [(5, 1), (191961, 1), (919610, 1), (91961, 1), (91961, 2)])  # ties by TESS ID, then signal
        _, found = self.search(order_by='ephemeris__period', then_order_by='tic__Tmag')
        self.assertEqual(found, [(91961, 1), (191961, 1), (919610, 1), (91961, 2), (5, 1)])

    def test_missing_or_unknown_ordering_falls_back_to_tess_id(self):
        for params in ({}, {'order_by': 'password'}, {'order_by': 'tic__Tmag; DROP', 'then_order_by': '-x'}):
            with self.subTest(params=params):
                _, found = self.search(**params)
                self.assertEqual(found, [(5, 1), (91961, 1), (91961, 2), (191961, 1), (919610, 1)])

    def test_filters(self):
        _, found = self.search(order_by='tic__tess_id', **{'tic__Tmag_min': '7.5', 'ephemeris__period_max': '2.5'})
        self.assertEqual(found, [(91961, 1), (191961, 1), (919610, 1)])

    def test_every_form_field_is_a_filter(self):
        response = self.client.get(reverse('search'))
        names = set(re.findall(r'name="(\w+)_(?:min|max)"', response.content.decode()))
        self.assertIn('tic__sectors__sector_id', names)
        self.assertLessEqual(names, set(SearchResultsView.filters))
        self.assertContains(response, 'max="97"', count=4)  # sector IDs and number of sectors, up to the latest sector

    def test_sector_filters_use_the_observed_sectors(self):
        _, found = self.search(tic__sectors__sector_id_min='97')
        self.assertEqual(found, [(91961, 1), (91961, 2)])
        _, found = self.search(tic__sectors__sector_id_min='2', tic__sectors__sector_id_max='3')
        self.assertEqual(found, [(5, 1), (91961, 1), (91961, 2), (191961, 1)])
        _, found = self.search(nsectors_min='2')
        self.assertEqual(found, [(91961, 1), (91961, 2)])
        _, found = self.search(nsectors_max='0')
        self.assertEqual(found, [(919610, 1)])
        # TIC 91961 matches the sector filter in three sectors, which must not inflate its count of three:
        _, found = self.search(tic__sectors__sector_id_min='1', nsectors_min='3', nsectors_max='3')
        self.assertEqual(found, [(91961, 1), (91961, 2)])

    def test_signal_filter(self):
        _, found = self.search(signal_id_min='2')
        self.assertEqual(found, [(91961, 2)])

    def test_csv_lists_the_observed_sectors(self):
        response, _ = self.search(display_format='csv', c=['tic__tess_id', 'sectors'], tic__tess_id_min='191961', tic__tess_id_max='191961')
        self.assertRegex(response.content.decode(), r'0000191961,\s*3,')

    def test_every_list_has_the_sectors_of_the_tic_in_order(self):
        # the main page, the search results, the csv and the MAST export:
        self.assertContains(self.client.get(reverse('main')), '<td> 1, 2, 97 </td>', count=2)
        self.assertContains(self.search(tic='91961', c=['sectors'])[0], '<td> 1, 2, 97 </td>', count=2)
        self.assertContains(self.search(display_format='csv', c=['sectors'])[0], '1;2;97,', count=2)
        header, *rows = csv.reader(self.client.get(reverse('mast_export')).content.decode().splitlines())
        self.assertEqual((header[0], header[1], header[-1]), ('tess_id', 'signal_id', 'sectors'))
        self.assertEqual([(row[0], row[1], row[-1]) for row in rows], [
            ('91961', '1', '1,2,97'), ('91961', '2', '1,2,97'), ('191961', '1', '3'), ('919610', '1', ''), ('5', '1', '2'),
        ])

    def test_lists_take_as_many_queries_for_more_ebs(self):
        everything = {'c': SearchResultsView.columns}
        pages = (
            (reverse('main'), {}), (reverse('mast_export'), {}), (reverse('search_results'), {'tic': '9'}),
            (reverse('search_results'), everything), (reverse('search_results'), {**everything, 'display_format': 'csv'}),
        )

        def queries():
            counts = []
            for url, params in pages:
                with CaptureQueriesContext(connection) as captured:
                    self.assertEqual(self.client.get(url, params).status_code, 200)
                counts.append(len(captured))
            return counts

        before = queries()
        self.assertLessEqual(max(before), 5)
        provenance = Provenance.objects.create(name='QLP')
        for tess_id in range(9000, 9020):
            tic = TIC.objects.create(tess_id=tess_id)
            tic.sectors.add(*Sector.objects.all())
            tic.provenances.add(provenance)
            ephemeris = Ephemeris.objects.create(tic=tic, source=EphemerisSource.objects.get(), period=1.0)
            EB.objects.create(tic=tic, disposition=Disposition.CONFIRMED, ephemeris=ephemeris)
        self.assertEqual(queries(), before)

    def test_csv_dates_around_new_year(self):
        # these days are in the ISO week of the other year:
        EB.objects.filter(tic__tess_id=5).update(date_added=datetime(2027, 1, 1, 12, tzinfo=tz.utc), date_modified=datetime(2024, 12, 30, 12, tzinfo=tz.utc))
        response, _ = self.search(display_format='csv', c=['date_added', 'date_modified'], tic__tess_id_max='5')
        self.assertRegex(response.content.decode(), r'2027-01-01 12:00:00,\s*2024-12-30 12:00:00,')

    def test_csv_header_lines_up_with_the_rows(self):
        TIC.objects.filter(tess_id=191961).update(glon=10.0, glat=-20.0)
        # selected in another order than the columns, as the search form lists latitude first:
        response, _ = self.search(
            display_format='csv', c=['tic__glat', 'tic__glon', 'date_modified', 'tic__tess_id'],
            tic__tess_id_min='191961', tic__tess_id_max='191961',
        )
        self.assertContains(response, 'tic__tess_id,date_modified,tic__glon,tic__glat <br>')
        self.assertRegex(response.content.decode(), r'0000191961,\s*\d{4}-\d\d-\d\d \d+:\d\d:\d\d,\s*10\.000000,\s*-20\.000000,')

    def test_pagination_shows_with_more_than_one_page(self):
        eb = EB.objects.first()
        for count, shown in ((100, False), (101, True)):
            with self.subTest(count=count):
                html = render_to_string('catalog/ebtable.html', {
                    'ebs': Paginator([eb] * count, 100).get_page(1), 'ebno': count, 'fields': ['tic__tess_id'], 'link': '?',
                })
                self.assertEqual('Page 1 of 2' in html, shown)

    def test_bad_numbers_are_a_bad_request(self):
        for value in ('abc', 'nan', 'inf', '1e999'):
            with self.subTest(value=value):
                response = self.client.get(reverse('search_results'), {'order_by': 'tic__tess_id', 'tic__Tmag_min': value})
                self.assertEqual(response.status_code, 400)

    def test_unknown_display_format_is_paginated_html(self):
        response, _ = self.search(display_format='xml')
        self.assertEqual(response.context['format'], 'html')


class StagedTests(TestCase):
    """Staged EBs are shown to users who are logged in, and to nobody else."""

    @classmethod
    def setUpTestData(cls):
        cls.source = EphemerisSource.objects.create(model='QATS', author='A. Searcher')
        cls.user = User.objects.create_user('curator')
        # TESS ID, and the period and disposition of each signal:
        for tess_id, signals in (
            (100, [(1.111, 'confirmed')]),
            (101, [(2.222, 'candidate')]),
            (102, [(3.333, 'staged')]),                        # only a staged signal
            (103, [(4.444, 'confirmed'), (5.555, 'staged')]),  # a staged signal next to one in the catalog
            (104, [(6.666, 'candidate'), (7.777, 'staged')]),  # and next to one that is not in it
        ):
            tic = TIC.objects.create(tess_id=tess_id, ra=12.345678)
            for signal_id, (period, disposition) in enumerate(signals, start=1):
                ephemeris = Ephemeris.objects.create(tic=tic, source=cls.source, bjd0=1000.0, period=period)
                EB.objects.create(tic=tic, signal_id=signal_id, disposition=disposition, ephemeris=ephemeris)
        cls.public = [(100, 1), (101, 1), (103, 1), (104, 1)]
        cls.all = [(100, 1), (101, 1), (102, 1), (103, 1), (103, 2), (104, 1), (104, 2)]

    def search(self, **params):
        response = self.client.get(reverse('search_results'), params)
        self.assertEqual(response.status_code, 200)
        return response, [(eb.tic.tess_id, eb.signal_id) for eb in response.context['page_of_EBs']]

    def page(self, address):
        response = self.client.get(f'/{address}')
        self.assertEqual(response.status_code, 200)
        return response

    def assert_only_staged_message(self, response, date=None):
        message = 'This system is currently staged for inclusion in the TESS EB catalog.'
        text = ' '.join(re.sub(r'<[^>]*>', ' ', response.content.decode()).split())
        self.assertIn(f'{message} The tentative release date is {date}.' if date else message, text)
        self.assertEqual('tentative release date' in text, date is not None)
        for leak in ('12.3456', '3.333', '5.555', '7.777', 'plots/', 'lc_data'):
            self.assertNotIn(leak, response.content.decode())

    def test_search_leaves_staged_ebs_out(self):
        response, found = self.search()
        self.assertEqual(found, self.public)
        self.assertContains(response, '4 objects satisfy')
        for params in ({'ephemeris__period_min': '3', 'ephemeris__period_max': '4'}, {'signal_id_min': '2'}, {'disposition': 'staged'}, {'staged_only': 'on'}):
            with self.subTest(params=params):
                self.assertEqual(self.search(**params)[1], [])

    def test_search_when_logged_in(self):
        self.client.force_login(self.user)
        self.assertEqual(self.search()[1], self.all)
        self.assertEqual(self.search(disposition='staged')[1], [(102, 1), (103, 2), (104, 2)])

    def test_csv(self):
        columns = {'display_format': 'csv', 'c': ['tic__tess_id', 'period', 'flags']}
        self.assertNotContains(self.search(**columns)[0], '3.3330000')
        self.client.force_login(self.user)
        self.assertRegex(self.search(**columns)[0].content.decode(), r'0000000102,\s*3\.3330000,\s*S,')

    def test_quick_search(self):
        self.assertEqual(self.search(tic='10')[1], self.public)
        self.assertEqual(self.search(tic='102')[1], [])
        self.client.force_login(self.user)
        response, found = self.search(tic='102')
        self.assertEqual(found, [(102, 1)])
        self.assertContains(response, 'Staged: not public yet')

    def test_the_search_form_offers_staged_ebs_when_logged_in(self):
        self.assertNotContains(self.client.get(reverse('search')), 'staged')
        self.client.force_login(self.user)
        self.assertContains(self.client.get(reverse('search')), '<option value="staged" >Staged</option>')

    def test_catalog_and_mast_export_have_no_staged_ebs(self):
        self.client.force_login(self.user)
        self.assertEqual([eb.tic.tess_id for eb in self.page('').context['page_of_EBs']], [100, 103])
        self.assertNotIn('5.555', self.client.get(reverse('mast_export')).content.decode())

    def test_page_of_a_staged_eb(self):
        for address in ('0000000102', '0000000102.01', '0000000102.QLP', '0000000102.QLP.01', '0000000102?signals=all'):
            with self.subTest(address=address):
                self.assert_only_staged_message(self.page(address))
        self.assertContains(self.page('0000000999'), 'This TESS ID is not in the catalog.')

    def test_tentative_release_date(self):
        today = timezone.localdate()
        ebs = EB.objects.filter(tic__tess_id=102)
        for days in (0, 20):
            with self.subTest(days=days):
                date = today + timedelta(days=days)
                ebs.update(release_date=date)
                self.assert_only_staged_message(self.page('0000000102'), date=f'{date:%b} {date.day}, {date.year}')
        ebs.update(release_date=today - timedelta(days=1))  # no longer tentative, nor true
        self.assert_only_staged_message(self.page('0000000102'))

    def test_a_staged_signal_next_to_a_public_one(self):
        for tess_id, period in ((103, '4.444'), (104, '6.666')):
            with self.subTest(tess_id=tess_id):
                for address in (f'{tess_id}', f'{tess_id}?signals=all', f'{tess_id}.01'):
                    response = self.page(address)
                    self.assertContains(response, period)
                    self.assertNotContains(response, 'other signal')
                    for leak in ('5.555', '7.777', 'taged', f'{tess_id:010d}.02'):
                        self.assertNotContains(response, leak)
                for address in (f'{tess_id}.02', f'{tess_id}.QLP.02'):
                    self.assert_only_staged_message(self.page(address))

    def test_page_when_logged_in(self):
        self.client.force_login(self.user)
        EB.objects.filter(tic__tess_id=102).update(release_date=date(2027, 1, 10))
        response = self.page('0000000102')
        self.assertContains(response, '3.333')
        self.assertContains(response, 'Staged (withheld until Jan 10, 2027)')
        self.assertNotContains(response, 'currently staged')
        self.assertContains(self.page('0000000103'), '1 other signal of this TIC is not in the catalog')
        self.assertContains(self.page('0000000103.02'), '5.555')

    def test_history_of_a_staged_eb(self):
        EB.objects.get(tic__tess_id=104, signal_id=2).add_history('period: 7 -> 8')
        self.assertNotContains(self.page('0000000104'), 'period: 7')
        self.client.force_login(self.user)
        self.assertContains(self.page('0000000104'), 'period: 7')

    def test_light_curve(self):
        lc = {'QLP': np.array([(1.0, 1.0), (2.0, 1.0)], dtype=[('times', 'f8'), ('fluxes', 'f8')])}
        with mock.patch.object(backend, 'load_data', return_value=lc):
            def status(tess_id):
                return self.client.get(reverse('lightcurve', kwargs={'tess_id': tess_id, 'provenance': 'QLP'})).status_code
            self.assertEqual([status(tess_id) for tess_id in (101, 102, 103)], [200, 404, 200])
            self.client.force_login(self.user)
            self.assertEqual(status(102), 200)

    def test_periodogram(self):
        spd = {'QLP': {'periods': np.array([1.0]), 'powers': np.array([2.0])}}
        with mock.patch.object(backend, 'load_data', return_value=spd):
            def status(tess_id):
                return self.client.get(reverse('periodogram', kwargs={'tess_id': tess_id, 'provenance': 'QLP'})).status_code
            self.assertEqual([status(tess_id) for tess_id in (101, 102, 103)], [200, 404, 200])
            self.client.force_login(self.user)
            self.assertEqual(status(102), 200)

    def test_an_unreleased_false_positive_stays_hidden(self):
        eb = EB.objects.get(tic__tess_id=102)
        EB.objects.filter(pk=eb.pk).update(release_date=timezone.localdate() + timedelta(days=20))
        DispositionEntry.objects.create(eb=eb, disposition='false_positive', reason='Too shallow.')
        self.assertEqual(self.search(tic='102')[1], [])
        self.assertEqual(self.search(disposition='false_positive')[1], [])
        response = self.page('0000000102')
        for leak in ('3.333', 'Too shallow', 'alse positive'):
            self.assertNotContains(response, leak)

        # until it has no release date anymore:
        EB.objects.filter(pk=eb.pk).update(release_date=None)
        self.assertEqual(self.search(disposition='false_positive')[1], [(102, 1)])
        self.assertContains(self.page('0000000102'), 'Too shallow')


class DispositionTests(TestCase):
    """The disposition of an EB, the log that sets it, and the pages that show and change them."""

    @classmethod
    def setUpTestData(cls):
        cls.user = User.objects.create_user('curator', is_staff=True, is_superuser=True)
        cls.ebs = {}
        for tess_id, disposition in enumerate(Disposition.values, start=1):
            cls.ebs[disposition] = EB.objects.create(tic=TIC.objects.create(tess_id=tess_id), disposition=disposition)

    def entries(self, eb):
        return [(entry.disposition, entry.reason) for entry in eb.disposition_log.all()]

    def test_a_new_eb_is_a_candidate(self):
        self.assertEqual(EB.objects.create(tic=TIC.objects.create(tess_id=9)).disposition, 'candidate')

    def test_the_latest_entry_sets_the_disposition(self):
        eb, before = self.ebs['candidate'], timezone.now()
        DispositionEntry.objects.create(eb=eb, disposition='confirmed', reason='Deep eclipses.')
        DispositionEntry.objects.create(eb=eb, disposition='false_positive', reason='Of the neighbor, though.')
        eb.save()  # the instance that the entries were made with is up to date
        eb.refresh_from_db()
        self.assertEqual(eb.disposition, 'false_positive')
        self.assertGreater(eb.date_modified, before)
        self.assertEqual(self.entries(eb), [('false_positive', 'Of the neighbor, though.'), ('confirmed', 'Deep eclipses.')])

    def test_an_entry_does_not_change(self):
        entry = DispositionEntry.objects.create(eb=self.ebs['candidate'], disposition='confirmed', reason='Deep eclipses.')
        entry.reason = 'Something else.'
        with self.assertRaisesMessage(ValueError, 'only added to'):
            entry.save()

    def search(self, **params):
        response = self.client.get(reverse('search_results'), params)
        return response, [eb.disposition for eb in response.context['page_of_EBs']]

    def test_search(self):
        self.assertEqual(self.search()[1], ['candidate', 'confirmed', 'false_positive'])
        self.assertEqual(self.search(disposition='')[1], ['candidate', 'confirmed', 'false_positive'])
        for disposition in ('candidate', 'confirmed', 'false_positive'):
            with self.subTest(disposition=disposition):
                self.assertEqual(self.search(disposition=disposition)[1], [disposition])
        self.assertEqual(self.client.get(reverse('search_results'), {'disposition': 'perhaps'}).status_code, 400)

    def test_addresses_of_earlier_searches(self):
        self.client.force_login(self.user)
        self.assertEqual(self.search(incat_only='on')[1], ['confirmed'])
        self.assertEqual(self.search(staged_only='on')[1], ['staged'])
        self.assertEqual(self.search(staged_only='on', incat_only='on')[1], ['staged'])
        content = self.search(display_format='csv', c=['in_catalog', 'tic__tess_id'])[0].content.decode()
        self.assertRegex(content, r'in_catalog,tic__tess_id')
        self.assertRegex(content, r'False,\s*0000000001,')
        self.assertRegex(content, r'True,\s*0000000003,')

    def test_search_results_mark_false_positives(self):
        self.assertContains(self.search(tic='4')[0], 'False positive')  # among the flags, which the quick search shows
        content = self.search(display_format='csv', c=['disposition', 'tic__tess_id', 'flags'])[0].content.decode()
        self.assertRegex(content, r'false_positive,\s*0000000004,\s*F,')

    def test_the_search_form_starts_with_the_catalog(self):
        response = self.client.get(reverse('search'))
        self.assertContains(response, '<option value="confirmed" selected>Confirmed (in the catalog)</option>', html=True)

    def test_the_log_is_public_except_for_who_made_the_entries(self):
        self.assertNotContains(self.client.get('/1'), 'Attribution')  # nothing in it yet
        DispositionEntry.objects.create(
            eb=self.ebs['candidate'], disposition='false_positive', reason='Deeper on <TIC 2>.', user=self.user,
            attribution='A. Colleague', reference='https://example.org/paper',
        )
        response = self.client.get('/1')
        self.assertContains(response, 'Deeper on &lt;TIC 2&gt;.')
        self.assertContains(response, 'A. Colleague, <a href="https://example.org/paper"')
        self.assertNotContains(response, 'curator')
        self.client.force_login(self.user)
        self.assertContains(self.client.get('/1'), '<td> curator </td>')

    def change(self, name, **data):
        eb = self.ebs[name]
        data = {'action': 'disposition', 'eb': eb.pk, 'disposition': 'false_positive', 'reason': 'Seen on TIC 2.', **data}
        status = self.client.post(reverse('triage_api', kwargs={'tess_id': eb.tic.tess_id}), data).status_code
        eb = EB.objects.get(pk=eb.pk)
        return status, eb.disposition, eb.release_date

    def test_triage_needs_a_login(self):
        self.assertEqual(self.change('candidate'), (302, 'candidate', None))

    def test_triage(self):
        self.client.force_login(self.user)
        self.assertEqual(self.change('candidate', attribution=' A. Colleague ', reference='priv. comm.'), (200, 'false_positive', None))
        entry = self.ebs['candidate'].disposition_log.get()
        self.assertEqual((entry.reason, entry.attribution, entry.reference, entry.user), ('Seen on TIC 2.', 'A. Colleague', 'priv. comm.', self.user))

    def test_triage_release_date(self):
        self.client.force_login(self.user)
        day = date(2027, 1, 10)
        self.assertEqual(self.change('staged', disposition='staged', release_date=day), (200, 'staged', day))
        self.assertEqual(self.change('staged', release_date=day), (200, 'false_positive', day))
        self.assertEqual(self.change('staged', disposition='confirmed', release_date=day), (200, 'confirmed', None))  # public from now on
        self.assertEqual([(entry.username, entry.description) for entry in self.ebs['staged'].history.order_by('pk')], [
            ('curator', 'changed in triage: release_date: None -> 2027-01-10'),
            ('curator', 'changed in triage: release_date: 2027-01-10 -> None'),
        ])

    def test_triage_refuses(self):
        self.client.force_login(self.user)
        for data in (
            {'reason': ' '}, {'disposition': 'perhaps'}, {'attribution': 'x' * 201}, {'release_date': 'soon'}, {'release_date': '2027-02-30'},
            {'attribution': 'A. Colleague <colleague@example.org>'}, {'reason': 'Mail from colleague@example.org.'},
        ):
            with self.subTest(data=data):
                self.assertEqual(self.change('candidate', **data), (400, 'candidate', None))
        self.assertEqual(self.change('candidate', eb=self.ebs['confirmed'].pk)[0], 400)  # of another TIC
        self.assertFalse(DispositionEntry.objects.exists())

    def test_admin(self):
        self.client.force_login(self.user)
        eb = self.ebs['candidate']
        eb.origin.add(Origin.objects.create(name='test'))
        DispositionEntry.objects.create(eb=eb, disposition='candidate', reason='First look.')
        url = reverse('admin:catalog_eb_change', args=[eb.pk])
        self.assertNotContains(self.client.get(url), 'name="disposition"')  # only shown
        response = self.client.post(url, {
            'tic': eb.tic.pk, 'origin': [eb.origin.get().pk], 'signal_id': 1, 'source': 'LCF',
            'disposition_log-TOTAL_FORMS': 1, 'disposition_log-INITIAL_FORMS': 0,
            'disposition_log-0-disposition': 'confirmed', 'disposition_log-0-reason': 'Deep eclipses.', 'disposition_log-0-eb': eb.pk,
            'EB_history-TOTAL_FORMS': 0, 'EB_history-INITIAL_FORMS': 0,
        })
        self.assertEqual(response.status_code, 302, getattr(response, 'context', None) and response.context['errors'])
        eb.refresh_from_db()
        self.assertEqual(eb.disposition, 'confirmed')
        self.assertEqual(self.entries(eb), [('confirmed', 'Deep eclipses.'), ('candidate', 'First look.')])
        self.assertEqual(eb.disposition_log.first().user, self.user)


class SharedSignalTests(TestCase):
    """EBs with the same signal: linking them, and what follows from where the signal comes from."""

    # three neighbors with the same signal, as measured; the first two are recorded with it:
    CONFIRMED, STAGED, ORIGIN = 237117591, 237117595, 237117602
    RELEASE = date(2100, 1, 1)

    @classmethod
    def setUpTestData(cls):
        cls.user = User.objects.create_user('curator')
        cls.source = EphemerisSource.objects.create(model='QATS', version='1.0', author='A. Author')
        cls.tics = {
            tess_id: TIC.objects.create(tess_id=tess_id, ra=ra, dec=dec)
            for tess_id, ra, dec in ((cls.CONFIRMED, 269.902752, 55.038084), (cls.STAGED, 269.905148, 55.036812), (cls.ORIGIN, 269.893583, 55.026623), (5, 10.0, 10.0))
        }
        cls.eb = cls.add(cls.CONFIRMED, 6.79669, disposition=Disposition.CONFIRMED)
        cls.staged = cls.add(cls.STAGED, 6.79808, disposition=Disposition.STAGED, release_date=cls.RELEASE)

    @classmethod
    def add(cls, tess_id, period, **fields):
        tic = cls.tics[tess_id]
        ephemeris = Ephemeris.objects.create(tic=tic, source=cls.source, bjd0=1955.55, period=period) if period else None
        return EB.objects.create(tic=tic, ephemeris=ephemeris, **fields)

    def counterpart(self, tess_id, eb=None):
        return (eb or self.eb).counterpart(self.tics[tess_id], user=self.user)

    def state(self):
        """What each star has: its dispositions, and whether they are linked (+) or the origin (*)."""
        return {
            eb.tic.tess_id: eb.disposition + ('' if eb.shared_signal is None else '*' if eb.shared_signal.true_source == eb else '+')
            for eb in EB.objects.select_related('tic', 'shared_signal')
        }

    def reasons(self, eb):
        return [entry.reason for entry in eb.disposition_log.all()]

    def test_linking_leaves_the_dispositions_while_the_origin_is_not_known(self):
        self.eb.link(self.counterpart(self.STAGED), user=self.user)
        self.assertEqual(self.state(), {self.CONFIRMED: 'confirmed+', self.STAGED: 'staged+'})
        self.assertFalse(DispositionEntry.objects.exists())
        self.assertEqual([(entry.description, entry.username) for entry in self.staged.history.all()], [(SharedSignal.LINK_HISTORY, 'curator')])
        self.eb.link(self.staged)  # again
        self.assertEqual((SharedSignal.objects.count(), self.staged.history.count()), (1, 1))

    def test_a_star_without_the_signal_gets_it(self):
        neighbor = self.counterpart(self.ORIGIN)
        self.assertEqual((neighbor.signal_id, neighbor.disposition, neighbor.release_date), (1, 'candidate', None))
        self.assertEqual((neighbor.ephemeris.tic, neighbor.ephemeris.bjd0, neighbor.ephemeris.period), (self.tics[self.ORIGIN], 1955.55, 6.79669))
        self.assertEqual(neighbor.ephemeris.source.model, 'linking')  # it was not measured on this star
        self.assertEqual((self.reasons(neighbor), neighbor.disposition_log.get().user), ([SharedSignal.ADDED], self.user))
        self.assertEqual(self.counterpart(self.ORIGIN), neighbor)  # a double click does not add another

        # a star with another signal gets a second one:
        self.add(5, 1.23, disposition=Disposition.CONFIRMED)
        self.assertEqual(self.counterpart(5).signal_id, 2)

    def test_a_linked_eb_is_the_counterpart_whatever_its_period(self):
        neighbor = self.add(self.ORIGIN, 3.611)
        self.eb.link(neighbor)
        self.assertEqual(self.counterpart(self.ORIGIN), neighbor)

    def test_the_closest_period_is_the_counterpart(self):
        self.add(self.ORIGIN, 6.7920)
        closest = self.add(self.ORIGIN, 6.7970, signal_id=2)
        self.assertEqual(self.counterpart(self.ORIGIN), closest)

    def test_an_eb_without_a_period_is_taken_to_be_the_signal(self):
        neighbor = self.add(self.ORIGIN, None)
        self.assertEqual(self.counterpart(self.ORIGIN), neighbor)
        neighbor.refresh_from_db()
        self.assertEqual(neighbor.ephemeris.period, 6.79669)
        self.assertIn('filled in on linking', neighbor.history.get().description)
        # which unlinking keeps:
        self.eb.link(neighbor)
        neighbor.unlink()
        neighbor.refresh_from_db()
        self.assertEqual((neighbor.ephemeris.period, neighbor.shared_signal, neighbor.disposition), (6.79669, None, 'candidate'))

    def test_a_staged_eb_does_not_make_its_signal_public(self):
        public = self.add(self.ORIGIN, None)
        neighbor = self.counterpart(self.ORIGIN, self.staged)
        self.assertEqual((neighbor.signal_id, neighbor.disposition, neighbor.release_date), (2, 'staged', self.RELEASE))
        public.refresh_from_db()
        self.assertIsNone(public.ephemeris)

    def test_no_counterpart(self):
        with self.assertRaisesMessage(ValueError, 'its own star'):
            self.counterpart(self.CONFIRMED)
        with self.assertRaisesMessage(ValueError, 'has no period'):
            self.counterpart(self.CONFIRMED, self.add(self.ORIGIN, None))

    def test_setting_the_origin(self):
        # linked before or along with it, the outcome is the same:
        for linked_before in (True, False):
            with self.subTest(linked_before=linked_before), transaction.atomic():
                self.eb.refresh_from_db()
                self.eb.link(self.counterpart(self.STAGED))
                neighbor = self.counterpart(self.ORIGIN)
                if linked_before:
                    self.eb.link(neighbor)
                neighbor.set_as_origin('Gaia sees it here.', [self.eb], attribution='N. N.', reference='priv. comm.', user=self.user)
                self.assertEqual(self.state(), {self.CONFIRMED: 'false_positive+', self.STAGED: 'false_positive+', self.ORIGIN: 'confirmed*'})
                for eb in EB.objects.all():
                    entry = eb.disposition_log.first()
                    self.assertEqual((entry.reason, entry.attribution, entry.reference, entry.user), ('Gaia sees it here.', 'N. N.', 'priv. comm.', self.user))
                # the instances are up to date, so saving them does not undo it:
                self.assertEqual((self.eb.disposition, neighbor.disposition), ('false_positive', 'confirmed'))
                self.assertTrue(EB.objects.get(tic__tess_id=self.STAGED).is_unreleased)
                transaction.set_rollback(True)

    def test_a_star_that_is_linked_later_becomes_a_false_positive(self):
        self.eb.set_as_origin('Its own.', [self.staged])
        neighbor = self.counterpart(self.ORIGIN)
        self.eb.link(neighbor)
        self.assertEqual(self.state(), {self.CONFIRMED: 'confirmed*', self.STAGED: 'false_positive+', self.ORIGIN: 'false_positive+'})
        self.assertEqual(self.reasons(neighbor), [SharedSignal.SETTLED, SharedSignal.ADDED])
        self.assertEqual(self.reasons(self.eb), ['Its own.'])  # nothing changed for the others

    def periods(self):
        return {eb.tic.tess_id: eb.ephemeris.period for eb in EB.objects.select_related('tic', 'ephemeris') if eb.ephemeris.tic == eb.tic}

    def test_linked_stars_get_the_same_ephemeris(self):
        self.eb.link(self.staged)
        self.assertEqual(self.periods(), {self.CONFIRMED: 6.79669, self.STAGED: 6.79808})  # linking alone does not change them
        refined = Ephemeris.objects.create(tic=self.tics[self.CONFIRMED], source=self.source, bjd0=1955.546, period=6.797982, period_uncert=3e-6)
        for _ in range(2):  # the second time, nothing changes
            self.staged.refresh_from_db()
            self.staged.with_linked().use_ephemeris(refined, self.user)
            self.assertEqual(self.periods(), {self.CONFIRMED: 6.797982, self.STAGED: 6.797982})
            self.assertEqual([entry.description for entry in self.staged.history.order_by('pk')], [
                SharedSignal.LINK_HISTORY, 'ephemeris changed: 1955.55 + E x 6.79808 (QATS 1.0) -> 1955.546 + E x 6.797982 (linking 1.0)',
            ])
            self.assertEqual(self.tics[self.STAGED].ephemerides.count(), 2)  # its own stays in the list

        # a copy finds its way back to the ephemeris that it was made of:
        self.staged.refresh_from_db()
        self.assertEqual((self.staged.ephemeris.bjd0, self.staged.ephemeris.period_uncert), (1955.546, 3e-6))
        self.assertEqual(self.staged.ephemeris.on(self.tics[self.CONFIRMED]), refined)

        self.staged.unlink()
        self.assertEqual(self.periods(), {self.CONFIRMED: 6.797982, self.STAGED: 6.797982})

    def test_linked_stars_get_the_ephemeris_of_the_origin(self):
        self.staged.set_as_origin('Gaia sees it here.', [self.eb])
        later = self.add(self.ORIGIN, 6.7970)
        self.eb.link(later)
        self.assertEqual(self.periods(), {self.CONFIRMED: 6.79808, self.STAGED: 6.79808, self.ORIGIN: 6.79808})
        # the instances are up to date, so saving them does not undo it:
        self.assertEqual((self.eb.ephemeris.period, later.ephemeris.period), (6.79808, 6.79808))

    def test_correcting_the_origin(self):
        self.eb.set_as_origin('A first guess.', [self.staged, self.counterpart(self.ORIGIN)])
        EB.objects.get(tic__tess_id=self.ORIGIN).set_as_origin('Gaia sees it here.')
        self.assertEqual(self.state(), {self.CONFIRMED: 'false_positive+', self.STAGED: 'false_positive+', self.ORIGIN: 'confirmed*'})
        self.assertEqual(self.reasons(self.eb), ['Gaia sees it here.', 'A first guess.'])

    def test_a_staged_origin_stays_staged(self):
        self.staged.set_as_origin('Gaia sees it here.', [self.eb])
        self.assertEqual(self.state(), {self.CONFIRMED: 'false_positive+', self.STAGED: 'staged*'})
        # so does one that was a false positive before:
        self.eb.set_as_origin('Or here.')
        self.staged.refresh_from_db()
        self.staged.set_as_origin('No, there.')
        self.assertEqual(self.state(), {self.CONFIRMED: 'false_positive+', self.STAGED: 'staged*'})

    def test_a_staged_eb_without_a_date_is_not_made_public(self):
        EB.objects.filter(pk=self.staged.pk).update(release_date=None)
        with self.assertRaisesMessage(ValueError, 'staged without a release date'):
            self.eb.set_as_origin('Its own.', [self.staged])
        self.assertEqual(self.state(), {self.CONFIRMED: 'confirmed', self.STAGED: 'staged'})
        self.assertFalse(SharedSignal.objects.exists() or DispositionEntry.objects.exists())

    def test_an_origin_of_its_own(self):
        candidate = self.add(5, 1.23)
        candidate.set_as_origin('Deep eclipses.', user=self.user)
        self.assertEqual((candidate.disposition, candidate.shared_signal, self.reasons(candidate)), ('confirmed', None, ['Deep eclipses.']))

    def test_merging(self):
        neighbor, fourth = self.counterpart(self.ORIGIN), self.counterpart(5)
        neighbor.set_as_origin('Gaia sees it here.', [self.eb])
        fourth.link(self.staged)
        self.assertEqual(SharedSignal.objects.count(), 2)
        self.eb.link(fourth)
        self.assertEqual(SharedSignal.objects.count(), 1)
        self.assertEqual(self.state(), {self.CONFIRMED: 'false_positive+', self.STAGED: 'false_positive+', self.ORIGIN: 'confirmed*', 5: 'false_positive+'})

    def test_signals_of_different_stars_are_not_merged(self):
        self.eb.set_as_origin('Its own.', [self.counterpart(self.ORIGIN)])
        self.staged.set_as_origin('Its own.', [self.counterpart(5, self.staged)])
        before = self.state()
        with self.assertRaisesMessage(ValueError, 'come from different stars'):
            self.eb.link(self.staged)
        self.assertEqual(self.state(), before)

    def test_two_signals_of_a_star_are_not_linked(self):
        second = self.add(self.CONFIRMED, 1.23, signal_id=2)
        self.eb.link(self.staged)
        for one, other in ((self.eb, second), (self.staged, second)):
            with self.assertRaisesMessage(ValueError, 'two signals of the same star'):
                one.link(other)
        self.assertFalse(second.history.exists())

    def test_unlinking_removes_what_linking_added(self):
        for known in (False, True):
            with self.subTest(known=known):
                self.eb.refresh_from_db()
                self.eb.link(self.staged)
                if known:
                    self.eb.set_as_origin('Its own.')
                neighbor = self.counterpart(self.ORIGIN)
                self.eb.link(neighbor)
                neighbor.unlink()
                self.assertEqual(self.state(), {self.CONFIRMED: 'confirmed' + '+*'[known], self.STAGED: ('staged+', 'false_positive+')[known]})
                self.assertFalse(self.tics[self.ORIGIN].ephemerides.exists())

    def test_unlinking_keeps_what_has_been_looked_at(self):
        # an EB that was there before:
        self.eb.set_as_origin('Its own.', [self.staged])
        self.staged.unlink(user=self.user)
        self.assertEqual(self.state(), {self.CONFIRMED: 'confirmed', self.STAGED: 'staged'})
        self.assertEqual(self.reasons(self.staged), [SharedSignal.UNLINKED, 'Its own.'])
        self.assertFalse(SharedSignal.objects.exists())  # there is only one star left

        # one that linking added, but that was judged since, or got an ephemeris of its own:
        judged, measured = self.counterpart(self.ORIGIN), self.counterpart(5)
        self.eb.link(judged)
        self.eb.link(measured)
        DispositionEntry.add(judged, Disposition.CANDIDATE, 'Shallow, but there.')
        measured.add_history('ephemeris changed in triage')
        for eb in (judged, measured):
            eb.unlink()
            eb.refresh_from_db()
            self.assertEqual((eb.disposition, eb.shared_signal, eb.ephemeris.period), ('candidate', None, 6.79669))

    def test_the_origin_stays_linked(self):
        self.eb.set_as_origin('Its own.', [self.staged])
        with self.assertRaisesMessage(ValueError, 'comes from this star'):
            self.eb.unlink()
        with self.assertRaises(ProtectedError):
            self.eb.delete()
        self.eb.refresh_from_db()
        self.assertIsNotNone(self.eb.shared_signal)

    def test_dispositions_follow_from_the_origin(self):
        self.eb.set_as_origin('Its own.', [self.staged])
        self.client.force_login(self.user)
        for eb, disposition, message in (
            (self.eb, 'false_positive', 'The same signal on other stars comes from this one'),
            (self.staged, 'confirmed', f'This signal comes from TIC {self.CONFIRMED}'),
        ):
            with self.subTest(eb=eb):
                with self.assertRaisesMessage(ValidationError, message):
                    DispositionEntry.add(eb, disposition, 'Something else.')
                response = self.client.post(reverse('triage_api', kwargs={'tess_id': eb.tic.tess_id}), {
                    'action': 'disposition', 'eb': eb.pk, 'disposition': disposition, 'reason': 'Something else.', 'release_date': '',
                })
                self.assertContains(response, message, status_code=400)
        DispositionEntry.add(self.staged, 'false_positive', 'More evidence.')
        self.assertEqual(self.state(), {self.CONFIRMED: 'confirmed*', self.STAGED: 'false_positive+'})

    def test_an_email_address_is_refused(self):
        with self.assertRaises(ValidationError):
            self.eb.set_as_origin('Its own.', [self.staged], attribution='someone@example.com')
        self.assertEqual(self.state(), {self.CONFIRMED: 'confirmed', self.STAGED: 'staged'})

    def page(self, tess_id, **params):
        html = self.client.get(f'/{tess_id:010d}', params).content.decode()
        return re.sub(r'\s+', ' ', re.sub(r'<[^>]*>', '', html)), re.findall(r'href="(\d{10}\.\d\d)"', html)

    def test_the_pages_link_to_the_other_stars(self):
        self.assertNotIn('Same signal on', self.page(self.CONFIRMED)[0])
        neighbor = self.counterpart(self.ORIGIN)
        self.eb.link(neighbor)
        text, links = self.page(self.CONFIRMED)
        self.assertIn('Same signal on', text)
        self.assertEqual(links, [f'0{self.CONFIRMED}.01', f'0{self.ORIGIN}.01'])
        self.assertNotIn('(origin)', text)

        neighbor.set_as_origin('Gaia sees it here.')
        text, _ = self.page(self.CONFIRMED)
        self.assertIn('False positive', text)
        self.assertIn(f'{self.ORIGIN} (origin)', text)
        text, _ = self.page(self.ORIGIN)
        self.assertNotIn('False positive', text)
        self.assertIn('Gaia sees it here.', text)

    def test_the_pages_do_not_give_away_a_staged_star(self):
        self.eb.link(self.staged)
        self.assertNotIn(str(self.STAGED), self.page(self.CONFIRMED)[0])
        self.staged.set_as_origin('Gaia sees it elsewhere.')
        for logged_in in (False, True):
            if logged_in:
                self.client.force_login(self.user)
            text, _ = self.page(self.CONFIRMED)
            self.assertEqual(str(self.STAGED) in text, logged_in)
            self.assertIn('False positive', text)

    def test_the_admin_shows_what_is_linked(self):
        self.eb.set_as_origin('Its own.', [self.staged])
        self.client.force_login(User.objects.create_superuser('admin'))
        response = self.client.get(reverse('admin:catalog_eb_change', args=[self.staged.pk]))
        self.assertContains(response, f'0{self.CONFIRMED}:01, 0{self.STAGED}:01 (from 0{self.CONFIRMED}:01)')
        self.assertNotContains(response, 'name="shared_signal"')

    def test_separation(self):
        self.assertAlmostEqual(self.tics[self.CONFIRMED].separation(self.tics[self.STAGED]), 6.7, delta=0.1)
        self.assertIsNone(self.tics[self.CONFIRMED].separation(TIC(tess_id=9)))


class ProvenanceFilesTests(SimpleTestCase):
    """Finding a TIC's downloaded light curves, laid out as MAST downloads them."""

    def setUp(self):
        self.data_dir = self.enterContext(tempfile.TemporaryDirectory())
        self.tic = SimpleNamespace(tess_id=25078924, gaia_dr3_id=4660000000000000000)

    def download(self, collection, filename, observation=None):
        observation = observation or filename.removesuffix('.fits')
        path = os.path.join(self.data_dir, collection, observation, filename)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        open(path, 'w').close()
        return path

    def files(self, name):
        return provenances.get_provenance(name).files(self.tic, data_dir=self.data_dir)

    def test_files_of_the_tic_are_found_in_sector_order(self):
        s2 = self.download('TESS', 'tess2018234235059-s0002-0000000025078924-0121-s_lc.fits', 'tess2018234235059-s0002-0000000025078924-0121-s')
        s1 = self.download('TESS', 'tess2018206045859-s0001-0000000025078924-0120-s_lc.fits', 'tess2018206045859-s0001-0000000025078924-0120-s')
        self.download('TESS', 'tess2018206045859-s0001-0000000025078925-0120-s_lc.fits', 'tess2018206045859-s0001-0000000025078925-0120-s')
        self.download('HLSP', 'hlsp_qlp_tess_ffi_s0001-0000000025078924_tess_v01_llc.fits')
        self.assertEqual(self.files('SPOC'), [s1, s2])

    def test_files_named_by_gaia_id_are_found(self):
        tglc = self.download('HLSP', 'hlsp_tglc_tess_ffi_gaiaid-4660000000000000000-s0001-cam1-ccd1_tess_v1_llc.fits')
        self.assertEqual(self.files('TGLC'), [tglc])

    def test_files_of_a_neighbor_are_left_out(self):
        # MAST lists light curves of two Gaia sources for some TICs; both have the same cadences:
        paths = []
        for gaia_id, flux in ((4660000000000000000, 100.0), (4660000000000000128, 300.0)):
            paths.append(self.download('HLSP', f'hlsp_tglc_tess_ffi_gaiaid-{gaia_id}-s0001-cam1-ccd1_tess_v1_llc.fits'))
            Table({
                'time': [1325.5, 1325.6], 'aperture_flux': [flux, 3*flux + gaia_id % 1000], 'TESS_flags': [0, 0], 'TGLC_flags': [0, 0],
            }).write(paths[-1], format='fits', overwrite=True)

        tglc = provenances.get_provenance('TGLC')
        times, fluxes, _ = tglc.lc(tic=self.tic, files=paths)
        np.testing.assert_array_equal(times, [1325.5, 1325.6])
        np.testing.assert_allclose(fluxes, [0.5, 1.5])

        # a source that is not known to be the TIC's counts only if it is the only one:
        for gaia_id in (None, 4660000000000000999):
            self.tic.gaia_dr3_id = gaia_id
            self.assertEqual(tglc.of_tic(paths, self.tic), [])
            self.assertEqual(tglc.of_tic(paths[:1], self.tic), paths[:1])

        # all files of a provenance that names them by the TIC are the TIC's:
        self.assertEqual(provenances.get_provenance('QLP').of_tic(['a', 'b'], self.tic), ['a', 'b'])

    def test_a_file_downloaded_twice_is_found_once(self):
        first = self.download('HLSP', 'hlsp_qlp_tess_ffi_s0001-0000000025078924_tess_v01_llc.fits')
        self.download('HLSP', 'hlsp_qlp_tess_ffi_s0001-0000000025078924_tess_v01_llc.fits', 'hlsp_qlp_tess_ffi_s0001-0000000025078924_tess_v01_llc-2')
        self.assertEqual(self.files('QLP'), [first])

    def test_only_the_latest_version_of_a_qlp_sector_is_used(self):
        names = [f'hlsp_qlp_tess_ffi_{sector}-0000000025078924_tess_{version}_llc.fits' for sector, version in (
            ('s0074', 'v01'), ('s0075', 'v02'), ('s0075', 'v01'), ('s0075', 'v10'), ('s0076', 'v01'), ('s0076', 'v02'),
        )]
        paths = [self.download('HLSP', name) for name in names]
        self.assertEqual(self.files('QLP'), [paths[0], paths[3], paths[5]])

    def test_a_light_curve_is_read_from_the_files_given(self):
        # MAST replaced the first version, downloaded earlier, with the second:
        paths = []
        for version, flux in (('v01', 1.0), ('v02', 2.0)):
            paths.append(self.download('HLSP', f'hlsp_qlp_tess_ffi_s0075-0000000025078924_tess_{version}_llc.fits'))
            Table({
                'TIME': [3340.5, 3340.6], 'SAP_FLUX': [flux, 3.0], 'DET_FLUX_ERR': [0.1, 0.1], 'QUALITY': np.zeros(2, dtype=np.int32),
            }).write(paths[-1], format='fits', overwrite=True)

        times, fluxes, _ = provenances.get_provenance('QLP').lc(tic=self.tic, data_dir=self.data_dir, files=paths[1:])
        np.testing.assert_array_equal(times, [3340.5, 3340.6])
        np.testing.assert_allclose(fluxes, [2.0/2.5, 3.0/2.5])

    def test_a_tic_without_the_object_id_has_no_files(self):
        self.tic.gaia_dr3_id = None
        self.assertEqual(self.files('TGLC'), [])

    def halo_tess(self, tess_id=25078924, sector=8):
        name = f'hlsp_halo-tess_tess_ffi_{tess_id}-s{sector:04d}_tess'
        return self.download('HLSP', f'{name}_v1_lc.fits', name)

    def test_halo_tess_files_are_found_by_the_tic_without_leading_zeros(self):
        s8 = self.halo_tess()
        self.halo_tess(tess_id=250789240)
        self.halo_tess(tess_id=125078924)
        self.assertEqual(self.files('HALO-TESS'), [s8])

    def test_halo_tess_light_curve(self):
        # HALO-TESS files hold only NaNs as flux uncertainties, which must not cost the cadences;
        # excluded cadences (128) go, and scattered light (2048) stays, as for the other TESS provenances:
        Table({
            'TIME': [1517.5, 1517.6, 1517.7, 1517.8],
            'FLUX': [4000.0, 4100.0, 4200.0, np.nan],
            'FLUX_ERR': np.full(4, np.nan),
            'QUALITY': np.array([0, 128, 2048, 128], dtype=np.int32),
        }).write(self.halo_tess(), format='fits', overwrite=True)

        times, fluxes, ferrs = provenances.get_provenance('HALO-TESS').lc(tic=self.tic, data_dir=self.data_dir)
        np.testing.assert_array_equal(times, [1517.5, 1517.7])
        np.testing.assert_allclose(fluxes, [4000/4100, 4200/4100])
        self.assertTrue(np.isnan(ferrs).all())

    def pathos(self, sector, fluxes):
        path = self.download('HLSP', f'hlsp_pathos_tess_lightcurve_tic-0025078924-s{sector:04d}_tess_v1_llc.fits')
        n = len(fluxes)
        Table({
            'TIME': 1300.0 + 27*sector + np.arange(n), 'PSF_FLUX_COR': fluxes, 'AP1_FLUX_COR': np.full(n, 500.0), 'DQUALITY': np.zeros(n, dtype=np.int32),
        }).write(path, format='fits', overwrite=True)
        return path

    def test_pathos_cadences_without_a_measurement_are_left_out(self):
        # PATHOS writes a flux of 1 where it could not measure the star; the mean must not include it either:
        path = self.pathos(12, [100.0, 1.0, 104.0, 1.0, 96.0])
        times, fluxes, _ = provenances.get_provenance('PATHOS').lc(tic=self.tic, files=[path])
        np.testing.assert_array_equal(times, [1624.0, 1626.0, 1628.0])
        np.testing.assert_allclose(fluxes, [1.0, 1.04, 0.96])

    def test_a_file_without_valid_data_is_left_out(self):
        good, ones = self.pathos(12, [100.0, 102.0, 98.0]), self.pathos(13, [1.0, 1.0, 1.0])
        constant, nans = self.pathos(14, [7.0, 7.0, 7.0]), self.pathos(15, [np.nan, np.nan, np.nan])
        pathos = provenances.get_provenance('PATHOS')
        times, fluxes, _ = pathos.lc(tic=self.tic, files=[good, ones, constant, nans])
        np.testing.assert_array_equal(times, [1624.0, 1625.0, 1626.0])
        np.testing.assert_allclose(fluxes, [1.0, 1.02, 0.98])
        for column in pathos.lc(tic=self.tic, files=[ones, constant, nans]):
            self.assertEqual(len(column), 0)

    def tess_yso(self, tess_id=25078924, sector=5):
        name = f'hlsp_tess-yso_tess_ffi_s{sector:04d}-tic{tess_id:016d}_tess'
        return self.download('HLSP', f'{name}_v1.0_lc.fits', name)

    def test_tess_yso_files_are_found_in_sector_order(self):
        s32 = self.tess_yso(sector=32)
        s5 = self.tess_yso()
        self.tess_yso(tess_id=25078925)
        self.assertEqual(self.files('TESS-YSO'), [s5, s32])

    def test_tess_yso_light_curve(self):
        # flagged cadences include placeholders (FLUX 0, FLUX_ERR 99.999), and scattered light (2048)
        # stays, as for the other TESS provenances; a cadence without its uncertainty goes:
        Table({
            'TIME': [1437.99, 1438.01, 1438.03, 1438.05],
            'FLUX': [13000.0, 0.0, 13400.0, 13200.0],
            'FLUX_ERR': [10.0, 99.999, 11.0, np.nan],
            'QUALITY': np.array([0, 24704, 2048, 0], dtype=np.int16),
        }).write(self.tess_yso(), format='fits', overwrite=True)

        times, fluxes, ferrs = provenances.get_provenance('TESS-YSO').lc(tic=self.tic, data_dir=self.data_dir)
        np.testing.assert_array_equal(times, [1437.99, 1438.03])
        np.testing.assert_allclose(fluxes, [13000/13200, 13400/13200])
        np.testing.assert_allclose(ferrs, [10/13200, 11/13200])


class PeriodogramTests(SimpleTestCase):
    """run_lombscargle() gives the same periodogram as scipy's lombscargle(), which is much slower."""

    def light_curve(self, times):
        rng = np.random.default_rng(1)
        return {'times': times, 'fluxes': 1.0 + 0.1*np.sin(2*np.pi*times/1.7) + 0.01*rng.standard_normal(len(times))}

    def assert_same_as_scipy(self, data, **grid):
        spd = pipeline.run_lombscargle(data, **grid)
        flux = (data['fluxes'] - np.mean(data['fluxes']))/np.std(data['fluxes'])
        expected = lombscargle(np.array(data['times'], dtype=float), flux, spd['freqs'], normalize=False)
        self.assertEqual(spd['powers'].shape, spd['freqs'].shape)
        np.testing.assert_allclose(spd['powers'], expected, rtol=1e-8, atol=1e-9*np.max(expected))
        return spd

    def test_the_default_grid(self):
        # sectors that are years apart, at the times of the syndicated files (BJD - 2457000):
        rng = np.random.default_rng(2)
        times = np.sort(np.concatenate([rng.uniform(start, start + 27, 150) for start in (1325, 2036, 4300)]))
        self.assert_same_as_scipy(self.light_curve(times))

    def test_a_light_curve_longer_than_a_chunk(self):
        times = np.sort(np.random.default_rng(3).uniform(0, 27, 500))
        # 500 points: three chunks and a part of one
        spd = self.assert_same_as_scipy(self.light_curve(times), pstep=0.01, LS_CHUNK=150)
        self.assertAlmostEqual(spd['periods'][np.argmax(spd['powers'])], 1.7, delta=0.02)

    def test_other_grids(self):
        # the ephemeris page asks for its own periods; these are 1, 2, 745 (not a square) and 1,600 (a square) frequencies:
        data = self.light_curve(np.sort(np.random.default_rng(4).uniform(0, 27, 200)))
        for grid, size in (({'pmin': 5, 'pmax': 15, 'pstep': 15}, 1), ({'pmin': 5, 'pmax': 15, 'pstep': 6}, 2),
                           ({'pstep': 0.02}, 745), ({'pmin': 0.2, 'pmax': 5, 'pstep': 0.003}, 1600)):
            with self.subTest(grid=grid):
                self.assertEqual(len(self.assert_same_as_scipy(data, **grid)['freqs']), size)

    def test_even_sampling(self):
        # at a period of twice the cadence, every sine is 0:
        times = 0.05 * np.arange(200)
        power = pipeline.lombscargle(times, self.light_curve(times)['fluxes'] - 1.0, np.array([2*np.pi/0.2, 2*np.pi/0.1]))
        self.assertTrue(np.all(np.isfinite(power)))
        self.assertLess(power[1], 1.0)

    def test_a_syndicated_table(self):
        # columns read from a FITS file are big-endian:
        times = np.sort(np.random.default_rng(5).uniform(0, 27, 100))
        data = fits.table_to_hdu(Table(self.light_curve(times))).data
        self.assert_same_as_scipy(data, pstep=0.02)

    def test_a_constant_light_curve_has_no_power(self):
        # the page of the TIC leaves it out when the powers are NaN (see views.ApiPeriodogramView)
        with np.errstate(invalid='ignore'):
            spd = pipeline.run_lombscargle({'times': np.arange(50.0), 'fluxes': np.ones(50)}, pstep=0.02)
        self.assertTrue(np.all(np.isnan(spd['powers'])))


class RefineEphemerisTests(SimpleTestCase):
    BJD0, PERIOD = 1955.546, 6.797985

    def light_curve(self, sectors, secondary=0.01, noise=0.002, bjd0=BJD0, period=PERIOD, cadence=0.02):
        """The times and fluxes of an EB with eclipses of 5 hours, 0.02 deep, in sectors that start at these times."""
        times = np.concatenate([np.arange(start, start + 26, cadence) for start in sectors])
        fluxes = 1 + noise * np.random.default_rng(1).standard_normal(len(times))
        for phase, depth in ((0, 0.02), (0.47, secondary)):
            cycles = (times - bjd0) / period - phase
            fluxes -= depth * np.exp(-0.5 * ((cycles - np.round(cycles)) * period / 0.08) ** 2)
        return times, fluxes

    def assert_refined(self, light_curve, bjd0, period, expected_bjd0=BJD0, expected_period=PERIOD):
        refined_bjd0, refined_period, uncertainty = backend.refine_ephemeris(*light_curve, bjd0, period)
        self.assertAlmostEqual(refined_bjd0, expected_bjd0, delta=0.01)
        self.assertLess(abs(refined_period - expected_period), 5 * uncertainty)
        return uncertainty

    def test_a_period_that_is_off(self):
        # years of data with gaps; at 0.5% off, the eclipses drift through more than a whole period:
        light_curve = self.light_curve([1680, 1710, 1930, 2420, 2450, 3560])
        for change in (0, 1e-5, 1e-3, -5e-3):
            with self.subTest(change=change):
                uncertainty = self.assert_refined(light_curve, self.BJD0 + 0.1, self.PERIOD * (1 + change))
                self.assertLess(uncertainty, 1e-4)

    def test_a_short_period(self):
        # too many periods to try them all on all the data:
        light_curve = self.light_curve([1680, 1710, 1930, 2420, 3560], bjd0=1700.1, period=0.8123456, cadence=0.007)
        self.assert_refined(light_curve, 1700.1, 0.8123456 * 1.002, 1700.1, 0.8123456)

    def test_bjd0_moves_to_the_middle_of_the_nearest_eclipse(self):
        light_curve = self.light_curve([1930, 1960])
        secondary = self.BJD0 + 0.47 * self.PERIOD
        # near an eclipse, that one stays at phase 0, even if it is the shallower one:
        self.assert_refined(light_curve, self.BJD0 - 0.3, self.PERIOD)
        self.assert_refined(light_curve, secondary + 0.3, self.PERIOD, secondary)
        # far from both, it is the deepest one:
        self.assert_refined(light_curve, self.BJD0 + 0.25 * self.PERIOD, self.PERIOD)

    def test_bjd0_outside_the_data_moves_to_an_eclipse_in_the_data(self):
        light_curve = self.light_curve([1930, 1960])
        for bjd0 in (0, self.BJD0 - 100 * self.PERIOD, self.BJD0 + 100 * self.PERIOD):  # the page starts with 0
            with self.subTest(bjd0=bjd0):
                refined, _, _ = backend.refine_ephemeris(*light_curve, bjd0, self.PERIOD)
                self.assertTrue(1925 < refined < 1991)
                cycles = (refined - self.BJD0) / self.PERIOD
                self.assertAlmostEqual(cycles, round(cycles), delta=0.005)

    def test_outliers_and_missing_values(self):
        times, fluxes = self.light_curve([1680, 1930, 2420])
        fluxes[::97] = np.nan
        fluxes[50::500] += 1  # flares
        self.assert_refined((times, fluxes), self.BJD0, self.PERIOD * 1.001)

    def test_what_cannot_be_refined(self):
        times, fluxes = self.light_curve([1930, 1960])
        for light_curve, period, message in (
            ((times, fluxes), 40, 'there have to be at least two periods of data'),
            ((times[:10], fluxes[:10]), 0.05, 'there have to be at least two periods of data'),
            ((times, np.ones_like(times)), self.PERIOD, 'the light curve is constant'),
            ((times, fluxes), self.PERIOD * 1.0105, 'the best period is not within 1% of this one'),
        ):
            with self.subTest(message=message), self.assertRaisesMessage(ValueError, message):
                backend.refine_ephemeris(*light_curve, self.BJD0, period)


class GeometryTests(SimpleTestCase):
    """The geometric models, against the results of the original codes for the same light curve."""

    # a constant, two eclipses and an ellipsoidal variation with its minima at the first one:
    PARAMS = [1.01, 0.02, 0.3, 0.02, -0.47, 0.12, 0.025, 0.03]

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        rs = np.random.RandomState(42)
        cls.phases = np.sort(rs.random_sample(600) - 0.5)
        cls.fluxes = geometry.twogaussian(cls.phases, 'CG12E1', cls.PARAMS) + rs.normal(0, 0.004, 600)
        cls.ferrs = np.full(600, 0.004)

    def test_knot_search_matches_polyfit(self):
        # polyfit -i 1000 -s 0.01 -k -0.4 -0.1 0.1 0.4
        chain = geometry.ParabolaChain(*geometry.prepare(self.phases, self.fluxes, self.ferrs))
        self.assertAlmostEqual(chain.fit([-0.4, -0.1, 0.1, 0.4])[0][0] / 6.258330e+04, 1, places=6)
        knots, chi2 = geometry.search_knots(chain, [-0.4, -0.1, 0.1, 0.4], step=0.01, iters=1000)
        np.testing.assert_allclose(knots, [-0.483304516324, -0.013207220947, 0.054865797586, 0.400612927377], atol=1e-11)
        self.assertAlmostEqual(chi2 / 6.194202e+03, 1, places=6)
        np.testing.assert_allclose(chain.fit(knots)[1][0][:3], [
            [-1.900722169817, 1.016121202937, 0.899502053758],
            [220.447378417771, -14.819876761472, 0.957134502137],
            [-1.325291965213, 0.556574349264, 0.969839767072],
        ], rtol=1e-7)

    def test_chain_is_the_least_squares_fit(self):
        phases, fluxes, ferrs = geometry.prepare(self.phases, self.fluxes, self.ferrs * np.linspace(1, 2, 600))
        knots = np.array([-0.4, -0.1, 0.1, 0.4])
        chi2, coeffs = geometry.ParabolaChain(phases, fluxes, ferrs).fit(knots)
        model = geometry.polyfit(phases, knots, coeffs[0])
        self.assertAlmostEqual(np.sum(((fluxes - model) / ferrs)**2) / chi2[0], 1, places=9)
        first = (phases >= knots[0]) & (phases < knots[1])
        expected = np.polyfit(phases[first] - knots[0], fluxes[first], 2, w=1 / ferrs[first])
        np.testing.assert_allclose(coeffs[0][0], expected, rtol=1e-8)
        # continuous at each knot, and periodic:
        np.testing.assert_allclose(geometry.polyfit(knots - 1e-12, knots, coeffs[0]), geometry.polyfit(knots, knots, coeffs[0]), atol=1e-9)

    def test_chain_needs_points_between_knots(self):
        chain = geometry.ParabolaChain(*geometry.prepare(self.phases, self.fluxes, self.ferrs))
        self.assertEqual(chain.fit([-0.4, 0.1, 0.1 + 1e-6, 0.4])[0][0], np.inf)

    def test_twogaussian_matches_ligeor(self):
        fit = geometry.fit_twogaussian(self.phases, self.fluxes, self.ferrs)
        self.assertEqual(fit['func'], 'CG12E1')
        np.testing.assert_allclose(fit['params'], [
            1.0101404717, 0.0198716678, 0.2993975959, 0.0199731053, -0.4699218064, 0.1196230876, 0.0250163590, 0.0308588766,
        ], atol=1e-6)
        # (for one Gaussian and an ellipsoidal variation, ligeor does not have its minima at the eclipses)
        chi2 = {
            'C': 175526.437771, 'CE': 102273.310237, 'CG': 39567.576627,
            'CG12': 2475.335168, 'CG12E1': 576.050058, 'CG12E2': 638.968155,
        }
        for func, expected in chi2.items():
            self.assertLess(abs(fit['fits'][func]['chi2'] / expected - 1), 1e-6, func)
        self.assertAlmostEqual(fit['fits']['CG12E1']['bic'], 4895.801366, places=3)

    def test_twogaussian_eclipses_are_defined_as_in_gaia_catalogs(self):
        fit = geometry.fit_twogaussian(self.phases, self.fluxes, self.ferrs)
        grid = np.linspace(0, 1, 1000001)
        model = geometry.twogaussian(grid, fit['func'], fit['params'])
        for name, center, sigma in (('prim', *fit['params'][[1, 3]]), ('sec', *fit['params'][[4, 6]])):
            near = np.abs(grid - center % 1) < sigma
            self.assertAlmostEqual(fit['eclipses'][f'{name}_width'], 5.6 * sigma, places=9)
            self.assertAlmostEqual(fit['eclipses'][f'{name}_pos'], grid[near][np.argmin(model[near])], places=5)
            self.assertAlmostEqual(fit['eclipses'][f'{name}_depth'], model.max() - model[near].min(), places=5)

    def test_contact_binary(self):
        # the Gaussians overlap, so the constant is above all points, and they are wider than the widest eclipse
        params = [1.3, 0.0, 0.6, 0.11, 0.5, 0.5, 0.11]
        fluxes = geometry.twogaussian(self.phases, 'CG12', params) + np.random.RandomState(3).normal(0, 0.004, 600)
        fit = geometry.fit_twogaussian(self.phases, fluxes, self.ferrs)
        self.assertEqual(fit['func'], 'CG12')
        self.assertGreater(fit['params'][0], fluxes.max())
        self.assertLess(fit['fits']['CG12']['chi2'], 700)
        self.assertEqual((fit['eclipses']['prim_width'], fit['eclipses']['sec_width']), (0.4, 0.4))
        self.assertAlmostEqual((fit['eclipses']['prim_pos'] + 0.5) % 1, 0.5, delta=0.005)
        self.assertAlmostEqual(fit['eclipses']['sec_pos'], 0.5, delta=0.005)

    def test_simpler_model_is_picked_if_equally_good(self):
        rs = np.random.RandomState(3)
        for amplitude, func in ((0.0021, 'CG12'), (0.006, 'CG12E1')):
            fluxes = geometry.twogaussian(self.phases, 'CG12E1', [1.0, 0.0, 0.3, 0.02, 0.5, 0.2, 0.02, amplitude]) + rs.normal(0, 0.004, 600)
            fit = geometry.fit_twogaussian(self.phases, fluxes, self.ferrs)
            bics = [fit['fits'][name]['bic'] for name in ('CG12', 'CG12E1', 'CG12E2')]
            self.assertGreater(max(bics[1:]), bics[0])
            self.assertEqual('CG12' if bics[0] >= max(bics) - 30 else 'CG12E1', func)
            self.assertEqual(fit['func'], func)

    def test_validity(self):
        for func, params, expected in (
            ('CG', [1, 0.1, 0.2, 0.07], True),
            ('CG', [1, 0.1, 0.2, 0.08], False),  # too wide for the only eclipse
            ('CG12', [1, 0.1, 0.2, 0.08, -0.4, 0.2, 0.08], True),
            ('CG12E1', [1, 0.1, 0.2, 0.08, -0.4, 0.2, 0.08, 0.1], False),  # or with an ellipsoidal variation
            ('CG12', [1, 0.1, 0.2, 0.01, 0.17, 0.2, 0.01], False),  # too close
            ('CG12', [1, 0.1, 0.2, 0.01, 0.19, 0.2, 0.01], True),
            ('CG12', [1, 0.1, 0.2, 0.01, 0.1, 0.05, 0.3], True),  # on top of a variation, not of an eclipse
            ('CG12', [1, 0.1, 0.2, 0.01, 0.4, 0.2, 1e-5], False),  # fewer than three points in it
        ):
            with self.subTest(func=func, params=params):
                self.assertEqual(geometry._is_valid(func, np.array(params, dtype=float), self.phases), expected)

    def test_variation_does_not_hide_an_eclipse(self):
        # once per orbit, as with spots; the models do not have that, so one of the Gaussians is used for it
        fluxes = geometry.twogaussian(self.phases, 'CG12', [1.0, 0.0, 0.08, 0.01, 0.5, 0.05, 0.01])
        fluxes += 0.025 * np.sin(2 * np.pi * self.phases) + np.random.RandomState(3).normal(0, 0.004, 600)
        eclipses = geometry.fit_twogaussian(self.phases, fluxes, self.ferrs)['eclipses']
        self.assertAlmostEqual(eclipses['sec_pos'], 0.5, delta=0.003)
        self.assertAlmostEqual(eclipses['sec_width'], 0.056, delta=0.015)
        self.assertAlmostEqual(eclipses['sec_depth'], 0.05, delta=0.015)

    def test_variation_is_not_an_eclipse(self):
        fluxes = geometry.twogaussian(self.phases, 'CG', [1.0, 0.0, 0.08, 0.01])
        fluxes += 0.01 * np.cos(2 * np.pi * self.phases) + np.random.RandomState(3).normal(0, 0.004, 600)
        eclipses = geometry.fit_twogaussian(self.phases, fluxes, self.ferrs)['eclipses']
        self.assertAlmostEqual(eclipses['prim_width'], 0.056, delta=0.01)
        self.assertTrue(np.isnan(eclipses['sec_width']))

    def test_twogaussian_derivatives(self):
        phases = np.linspace(-0.5, 0.5, 101)
        params = {'C': 1.0, 'mu1': 0.1, 'd1': 0.2, 'sigma1': 0.09, 'mu2': -0.45, 'd2': 0.1, 'sigma2': 0.03, 'Aell': 0.05, 'phi0': 0.2}
        for func, names in geometry.TWOGAUSSIAN_PARAMS.items():
            values = np.array([params[name] for name in names])
            derivs = geometry._evaluate(phases, func, values)[1]
            for i, name in enumerate(names):
                step = np.zeros(len(names))
                step[i] = 1e-6
                numeric = (geometry.twogaussian(phases, func, values + step) - geometry.twogaussian(phases, func, values - step)) / 2e-6
                np.testing.assert_allclose(derivs[i], numeric, atol=1e-7, err_msg=f'{func}, {name}')

    def test_polyfit_finds_the_eclipses(self):
        fit = geometry.fit_polyfit(self.phases, self.fluxes, self.ferrs)
        self.assertLess(fit['chi2'], 1800)  # polyfit's own search, above, ends at 6194
        self.assertAlmostEqual(fit['eclipses']['prim_pos'], 0.02, places=2)
        self.assertAlmostEqual(fit['eclipses']['sec_pos'], 0.53, places=2)
        self.assertGreater(fit['eclipses']['prim_depth'], fit['eclipses']['sec_depth'])
        for key in ('prim_width', 'sec_width'):
            self.assertTrue(0.05 < fit['eclipses'][key] < 0.12, key)

    def test_order_and_phase_range_do_not_matter(self):
        order = np.random.RandomState(1).permutation(600)
        expected = geometry.fit_geometry(self.phases, self.fluxes, self.ferrs)
        values = geometry.fit_geometry(self.phases[order] + 3, self.fluxes[order], self.ferrs[order])
        for key, value in expected.items():
            self.assertAlmostEqual(values[key], value, places=6, msg=key)

    def test_no_eclipses(self):
        flat = 1 + np.random.RandomState(3).normal(0, 0.004, 600)
        values = geometry.fit_geometry(self.phases, flat, self.ferrs)
        self.assertEqual({key for key in values if key.endswith('_2g') and values[key] is not None}, set())

    def test_one_eclipse(self):
        fluxes = geometry.twogaussian(self.phases, 'CG', [1.0, 0.1, 0.2, 0.02]) + np.random.RandomState(3).normal(0, 0.004, 600)
        values = geometry.fit_geometry(self.phases, fluxes)  # without uncertainties
        for model in ('pf', '2g'):
            self.assertAlmostEqual(values[f'prim_pos_{model}'], 0.1, places=2)
        self.assertAlmostEqual(values['prim_depth_2g'], 0.2, places=2)
        self.assertAlmostEqual(values['prim_width_2g'], 5.6 * 0.02, places=2)
        self.assertIsNone(values['sec_width_2g'])

    def test_polyfit_measures_v_shaped_eclipses(self):
        # with a knot at the bottom of the eclipse, no parabola has its minimum there
        fluxes = geometry.twogaussian(self.phases, 'CG', [1.0, 0.1, 0.2, 0.02]) + np.random.RandomState(3).normal(0, 0.004, 600)
        fit = geometry.fit_polyfit(self.phases, fluxes)
        self.assertLess(np.min(np.abs(fit['knots'] - 0.1)), 0.003)
        for key, value, tolerance in (('prim_pos', 0.1, 0.003), ('prim_width', 0.1, 0.02), ('prim_depth', 0.2, 0.03)):
            self.assertAlmostEqual(fit['eclipses'][key], value, delta=tolerance, msg=key)

    def test_too_few_points(self):
        with self.assertRaises(ValueError):
            geometry.fit_geometry(self.phases[:8], self.fluxes[:8], self.ferrs[:8])


class TriageTests(TestCase):
    """The triage page: the stars around a TIC, their eclipse depths, and what its buttons do."""

    TARGET, STAGED, ORIGIN, FAR = 237117591, 237117595, 237117602, 5

    @classmethod
    def setUpTestData(cls):
        cls.user = User.objects.create_user('curator')
        cls.source = EphemerisSource.objects.create(model='QATS', version='1.0', author='A. Author')
        cls.tics = {
            tess_id: TIC.objects.create(tess_id=tess_id, ra=ra, dec=dec, Tmag=Tmag) for tess_id, ra, dec, Tmag in (
                (cls.TARGET, 269.902752, 55.038084, 9.33), (cls.STAGED, 269.905148, 55.036812, 13.33),
                (cls.ORIGIN, 269.893583, 55.026623, 11.51), (cls.FAR, 269.902752, 55.138084, 10.0),
            )
        }
        cls.eb = cls.add(cls.TARGET, 1955.55, 6.79669, Disposition.CONFIRMED)
        cls.staged = cls.add(cls.STAGED, 1772.0, 6.79808, Disposition.STAGED, release_date=date(2100, 1, 1))
        cls.better = Ephemeris.objects.create(tic=cls.tics[cls.ORIGIN], source=cls.source, bjd0=1955.546, period=6.797985)

    @classmethod
    def add(cls, tess_id, bjd0, period, disposition, **fields):
        ephemeris = Ephemeris.objects.create(tic=cls.tics[tess_id], source=cls.source, bjd0=bjd0, period=period)
        return EB.objects.create(tic=cls.tics[tess_id], ephemeris=ephemeris, disposition=disposition, **fields)

    def setUp(self):
        self.client.force_login(self.user)
        self.data_dir = self.enterContext(tempfile.TemporaryDirectory())
        for name in ('syndicated_provenances', 'eclipse_depth', 'load_data'):
            self.enterContext(mock.patch.object(backend, name, functools.partial(getattr(backend, name), data_dir=self.data_dir)))
        self.fit_geometry = self.enterContext(mock.patch.object(EB, 'fit_geometry'))

    def url(self, name, tess_id=TARGET):
        return reverse(name, kwargs={'tess_id': tess_id})

    def post(self, action, status=200, **data):
        response = self.client.post(self.url('triage_api'), {'action': action, 'eb': self.eb.pk, **data})
        self.assertEqual(response.status_code, status, response.content)
        return response.json()

    def texts(self, answer):
        return {change['tess_id']: change['text'] for change in answer['changes']}

    def dispositions(self):
        return {eb.tic.tess_id: eb.disposition + ('*' if eb.shared_signal and eb.shared_signal.true_source == eb else '') for eb in EB.objects.all()}

    def light_curve(self, tess_id, depth, period=6.797985, noise=0.0, **others):
        """
        Syndicates a QLP light curve with eclipses that are `depth` deep, from three sectors over
        two years, and those of `others`, which are the depths by provenance.
        """
        times = np.concatenate([np.arange(start, start + 27, 0.02) for start in (1683.0, 1950.0, 2400.0)])
        phases = backend.bjd2phase(times, 1955.546, period)
        hdus = [fits.PrimaryHDU(header=fits.Header({'provs': ','.join(['QLP', *others])}))]
        for provenance, depth in {'QLP': depth, **others}.items():
            fluxes = np.where(np.abs(phases) < 0.02, 1 - depth, 1.0) + noise * np.random.default_rng(1).normal(size=len(times))
            table = Table([times, fluxes, np.full(len(times), 0.01)], names=('times', 'fluxes', 'ferrs'), meta={'extname': provenance})
            hdus.append(fits.table_to_hdu(table))
        fits.HDUList(hdus).writeto(f'{self.data_dir}/tic{tess_id:010d}.fits')

    def test_only_for_curators(self):
        self.client.logout()
        for name in ('triage', 'triage_api', 'neighbors', 'depths'):
            self.assertRedirects(self.client.get(self.url(name)), f'{reverse("login")}?next={self.url(name)}')
        self.assertEqual(self.client.post(self.url('triage_api'), {'action': 'link', 'eb': self.eb.pk, 'star': self.STAGED}).status_code, 302)
        self.assertFalse(SharedSignal.objects.exists())

    def test_page(self):
        response = self.client.get(self.url('triage'))
        config = response.context['config']
        self.assertEqual(sorted(config['own_brightness']), ['QLP', 'TESS-SPOC'])
        self.assertEqual(config['urls']['lightcurve'], '/api/tic/TESS_ID/lightcurve/PROVENANCE')
        self.assertEqual((config['urls']['page'], config['urls']['ephemerides']), ('/TESS_ID', '/ephem/TESS_ID'))
        self.assertEqual(config['state'], self.client.get(self.url('triage_api')).json())

    def test_state(self):
        self.light_curve(self.TARGET, 0.02)
        target, staged, origin = self.client.get(self.url('triage_api')).json()['stars']
        self.assertEqual((target['tess_id'], target['provenances']), (self.TARGET, ['QLP']))
        self.assertEqual((staged['tess_id'], round(staged['separation']), staged['direction'], staged['provenances']), (self.STAGED, 7, 'SE', []))
        self.assertEqual((origin['tess_id'], round(origin['separation']), origin['direction'], origin['signals']), (self.ORIGIN, 45, 'SSW', []))
        self.assertEqual([ephemeris['text'] for ephemeris in origin['ephemerides']], ['1955.546000 + E × 6.797985 (QATS 1.0)'])
        [signal] = staged['signals']
        self.assertEqual((signal['label'], signal['release_date'], signal['group'], signal['origin']), ('staged', '2100-01-01', None, False))
        for kind, dilutions in (('shared', [2.0, 40.8, 8.4]), ('own', [1.0, 39.8, 7.4])):  # 0, 4 and 2.18 mag fainter
            self.assertEqual([round(star['dilution'][kind], 1) for star in (target, staged, origin)], dilutions)

    def test_dilution_without_a_magnitude(self):
        for tess_id, unknown in ((self.STAGED, [self.STAGED]), (self.TARGET, [self.TARGET, self.STAGED, self.ORIGIN])):
            TIC.objects.filter(tess_id=tess_id).update(Tmag=None)
            stars = self.client.get(self.url('triage_api')).json()['stars']
            self.assertEqual([star['tess_id'] for star in stars if star['dilution'] is None], unknown)

    def test_similar_signals(self):
        farther = self.add(self.ORIGIN, 1955.55, 6.7990, Disposition.CANDIDATE)  # the same to 0.1% as well, but not the closest
        closest = self.add(self.ORIGIN, 1955.546 + 10 * 6.798 + 0.2, 6.7980, Disposition.CANDIDATE, signal_id=2)
        EB.objects.create(tic=self.tics[self.ORIGIN], signal_id=3)  # it has no ephemeris
        double = Ephemeris.objects.create(tic=self.tics[self.TARGET], source=self.source, bjd0=1955.55, period=13.5934)
        undated = Ephemeris.objects.create(tic=self.tics[self.TARGET], source=self.source, period=6.79669)
        ephemerides = {ephemeris['id']: ephemeris for star in self.client.get(self.url('triage_api')).json()['stars'] for ephemeris in star['ephemerides']}

        self.assertLess(farther.pk, closest.pk)
        same = [self.eb.pk, self.staged.pk, closest.pk]
        for ephemeris, same_period, same_epoch in (
            # the epoch of the staged star is 27 cycles earlier than that of the target, and 0.006 off in phase:
            (self.eb.ephemeris, same, same), (closest.ephemeris, same, same),
            (double, [], []), (undated, same, []),
        ):
            with self.subTest(ephemeris=ephemeris):
                found = ephemerides[ephemeris.pk]
                self.assertEqual((sorted(found['same_period']), sorted(found['same_epoch'])), (same_period, same_epoch))

        # it is what linking takes to be the same signal:
        self.assertEqual(self.eb.counterpart(self.tics[self.ORIGIN]), closest)
        self.assertEqual(self.eb.counterpart(self.tics[self.STAGED]), self.staged)

    def test_same_epoch(self):
        ephemeris = Ephemeris(bjd0=1000.0, period=2.0)
        for bjd0, is_same in ((1000.0, True), (1020.08, True), (979.92, True), (1020.12, False), (1001.0, False), (None, False)):
            with self.subTest(bjd0=bjd0):
                self.assertIs(ephemeris.has_same_epoch(Ephemeris(bjd0=bjd0, period=2.0)), is_same)
        self.assertIs(Ephemeris(period=2.0).has_same_epoch(ephemeris), False)

    def test_linked_stars_are_shown_however_far_they_are(self):
        self.assertNotIn(self.tics[self.FAR], triage.neighborhood(self.tics[self.TARGET]))
        self.eb.link(self.add(self.FAR, 1955.55, 6.7967, Disposition.CANDIDATE))
        self.assertIn(self.tics[self.FAR], triage.neighborhood(self.tics[self.TARGET]))

    def test_neighborhood_across_ra_0_and_at_the_pole(self):
        for tess_id, ra, dec in ((10, 0.01, -30.0), (11, 359.99, -30.0), (12, 0.5, -30.0), (20, 10.0, 89.99), (21, 190.0, 89.99), (30, None, None)):
            TIC.objects.create(tess_id=tess_id, ra=ra, dec=dec)
        for tess_id, neighbors in ((10, [11]), (11, [10]), (20, [21]), (30, [])):
            self.assertEqual([star.tess_id for star in triage.neighborhood(TIC.objects.get(tess_id=tess_id))], neighbors)
        [_, neighbor] = triage.state(TIC.objects.get(tess_id=11))['stars']
        self.assertEqual((round(neighbor['separation']), neighbor['direction']), (62, 'E'))

    def neighbors(self, **result):
        with mock.patch.object(backend._mast_neighbors, 'query_region', **result) as query:
            response = self.client.get(self.url('neighbors'))
        self.assertEqual(query.call_count, 1)  # the page waits for it, so it is not tried again
        self.assertEqual(query.call_args.kwargs, {'radius': 300 / 3600, 'catalog': 'TIC'})
        return response

    def test_neighbors(self):
        table = Table(rows=[
            (str(self.TARGET), 269.902752, 55.038084, 9.33, 'STAR', ''), ('7', 269.902752, 55.048084, 12.5, 'STAR', ''),
            ('8', 269.9, 55.04, 12.0, 'STAR', 'DUPLICATE'), ('9', 269.9, 55.04, 12.0, 'EXTENDED', ''), ('10', 269.9, 55.04, np.nan, 'STAR', ''),
        ], names=('ID', 'ra', 'dec', 'Tmag', 'objType', 'disposition'))
        table['disposition'] = MaskedColumn(table['disposition'], mask=[value == '' for value in table['disposition']])
        [star] = self.neighbors(return_value=table).json()['stars']
        self.assertEqual((star['tess_id'], round(star['separation'], 1), star['direction'], star['Tmag'], round(star['dilution']['shared'], 1)), (7, 36.0, 'N', 12.5, 19.5))

    def test_neighbors_when_mast_does_not_answer(self):
        with self.assertLogs(backend.logger, 'WARNING'):
            response = self.neighbors(side_effect=requests.exceptions.ReadTimeout('Read timed out.'))
        self.assertEqual((response.status_code, response.json()), (503, {'error': 'MAST is not responding at mast.stsci.edu'}))

    def test_neighbors_without_a_position(self):
        TIC.objects.filter(tess_id=self.TARGET).update(ra=None)
        self.assertContains(self.client.get(self.url('neighbors')), 'refresh its metadata', status_code=400)

    def depths(self, status=200, **data):
        response = self.client.get(self.url('depths'), {'provenance': 'QLP', 'bjd0': 1955.546, 'period': 6.797985, **data})
        self.assertEqual(response.status_code, status)
        answer = response.json()
        return answer if status != 200 else ({int(tess_id): round(depth, 3) for tess_id, depth in answer['depths'].items()}, answer['lined_up'])

    def test_depths(self):
        self.light_curve(self.TARGET, 0.02, noise=0.001)
        self.light_curve(self.ORIGIN, 0.17, noise=0.001)
        deep = {self.TARGET: 0.02, self.ORIGIN: 0.17}
        self.assertEqual(self.depths(), (deep, None))
        self.assertEqual(self.depths(start=1950, end=1977), (deep, None))
        self.assertEqual(self.depths(start=1950, end=1951), ({}, None))  # no eclipse in these times
        self.assertEqual(self.depths(bjd0=1953.0), ({self.TARGET: 0.0, self.ORIGIN: 0.0}, None))
        self.assertEqual(self.depths(provenance='SPOC'), ({}, None))

    def light_lost(self, provenance='QLP'):
        answer = self.client.get(self.url('depths'), {'provenance': provenance, 'bjd0': 1955.546, 'period': 6.797985}).json()
        return {int(tess_id): round(lost, 4) for tess_id, lost in answer['light_lost'].items()}

    def test_light_lost(self):
        # the staged star has the deepest eclipses, but it is 40 times fainter than the target, so it loses the least light:
        for tess_id, depth in ((self.TARGET, 0.018), (self.STAGED, 0.55), (self.ORIGIN, 0.17)):
            self.light_curve(tess_id, depth)
        self.assertEqual(self.depths()[0], {self.TARGET: 0.018, self.STAGED: 0.55, self.ORIGIN: 0.17})
        self.assertEqual(self.light_lost(), {self.TARGET: 0.018, self.STAGED: 0.0138, self.ORIGIN: 0.0228})
        self.assertEqual(self.light_lost('SPOC'), {})
        self.assertEqual(self.light_lost('unknown'), {})

        TIC.objects.filter(tess_id=self.STAGED).update(Tmag=None)
        self.assertEqual(self.light_lost(), {self.TARGET: 0.018, self.ORIGIN: 0.0228})
        with mock.patch.object(provenances.QLPProvenance, 'own_brightness', False):
            self.assertEqual((len(self.depths()[0]), self.light_lost()), (3, {}))
        TIC.objects.filter(tess_id=self.TARGET).update(Tmag=None)
        self.assertEqual((len(self.depths()[0]), self.light_lost()), (3, {}))

    def test_depths_with_a_period_that_is_a_little_off(self):
        self.light_curve(self.TARGET, 0.02, noise=0.001)
        self.light_curve(self.ORIGIN, 0.17, noise=0.001)
        self.assertEqual(backend.eclipse_depth(self.TARGET, 'QLP', 1955.546, 6.79)[0] < 0.01, True)
        depths, (start, end) = self.depths(period=6.79)
        self.assertEqual(depths, {self.TARGET: 0.02, self.ORIGIN: 0.17})
        self.assertAlmostEqual((start + end) / 2, 1955.546)

    def signal_depth(self, provenance, **data):
        query = {'provenance': provenance, 'bjd0': 1955.546, 'period': 6.797985, **data}
        answer = self.client.get(self.url('depths'), query).json()
        return answer['signal_depth'] and round(answer['signal_depth'], 3), answer['signal_provenance']

    def test_depth_of_the_signal(self):
        self.light_curve(self.TARGET, 0.02, noise=0.001, SPOC=0.03, TARS=0.001, TGLC=0.0)
        self.light_curve(self.ORIGIN, 0.17, noise=0.001, TASOC=0.17)
        for provenance, expected in (
            ('QLP', (0.02, 'QLP')), ('SPOC', (0.03, 'SPOC')),
            ('TARS', (0.03, 'SPOC')),  # it has the eclipses, but hardly
            ('TGLC', (0.03, 'SPOC')),  # it does not have them
            ('TASOC', (0.03, 'SPOC')),  # it only has a light curve of another star
        ):
            with self.subTest(provenance=provenance):
                self.assertEqual(self.signal_depth(provenance), expected)
        self.assertEqual(self.signal_depth('QLP', start=1950, end=1951), (0.03, 'SPOC'))  # no eclipse in these times
        self.assertEqual(self.signal_depth('TARS', period=6.79), (0.03, 'SPOC'))  # they only line up near bjd0
        self.assertEqual(self.signal_depth('QLP', bjd0=1953.0), (None, None))  # there are no eclipses

    def test_depth_that_the_origin_needs(self):
        # the staged star shows the eclipses of the origin, which is 5.3 times brighter, but they are deeper on it than there:
        self.light_curve(self.STAGED, 0.55, SPOC=0.02)
        url = reverse('triage_api', kwargs={'tess_id': self.STAGED})
        [origin] = [star for star in self.client.get(url).json()['stars'] if star['tess_id'] == self.ORIGIN]
        url = reverse('depths', kwargs={'tess_id': self.STAGED})
        for provenances, needed in ((['QLP', 'SPOC'], 0.10), (['SPOC'], 0.02)):
            with self.subTest(provenances=provenances), mock.patch.object(backend, 'syndicated_provenances', return_value=provenances):
                answer = self.client.get(url, {'provenance': 'SPOC', 'bjd0': 1955.546, 'period': 6.797985}).json()
                self.assertEqual(answer['signal_provenance'], provenances[0])
                self.assertEqual(round(answer['signal_depth'] * origin['dilution'][answer['dilution']], 2), needed)

    def test_depth_of_the_signal_without_a_light_curve(self):
        self.light_curve(self.ORIGIN, 0.17, noise=0.001)
        self.assertEqual(self.signal_depth('QLP'), (None, None))
        self.assertEqual(self.signal_depth(''), (None, None))

    def test_depths_need_an_ephemeris(self):
        for data in ({'period': 0}, {'period': 'x'}, {'bjd0': 'nan'}, {'end': 'inf'}, {'bjd0': ''}):
            with self.subTest(data=data):
                self.assertIn('must be', self.depths(400, **data)['error'])

    def test_link_and_unlink(self):
        answer = self.post('link', star=self.STAGED, ephemeris=self.better.pk)
        self.assertEqual(self.texts(answer), {self.TARGET: 'linked', self.STAGED: 'linked; withheld until 2100-01-01'})
        groups = {signal['group'] for star in answer['state']['stars'] for signal in star['signals']}
        self.assertEqual(groups, {SharedSignal.objects.get().pk})

        # a star without the signal gets it, with the ephemeris that is selected on the page:
        text = self.texts(self.post('link', star=self.ORIGIN, ephemeris=self.better.pk))[self.ORIGIN]
        self.assertEqual(text, 'added with the ephemeris 1955.546000 + E × 6.797985 (QATS 1.0); candidate; public from now on')
        added = EB.objects.get(tic=self.tics[self.ORIGIN])
        self.assertEqual((added.ephemeris, added.shared_signal), (self.better, SharedSignal.objects.get()))

        self.assertEqual(self.texts(self.post('unlink', eb=added.pk)), {self.ORIGIN: 'removed again, as only the link had added it'})
        self.assertEqual(self.texts(self.post('unlink')), {self.TARGET: 'not linked anymore', self.STAGED: 'not linked anymore; withheld until 2100-01-01'})
        self.assertFalse(SharedSignal.objects.exists())

    def test_set_as_origin(self):
        data = {'star': self.ORIGIN, 'also': [self.STAGED], 'ephemeris': self.better.pk}
        changes = {
            self.TARGET: 'confirmed → false positive; '
                         'ephemeris: 1955.550000 + E × 6.796690 (QATS 1.0) → 1955.546000 + E × 6.797985 (linking 1.0); linked',
            self.STAGED: 'staged → false positive; '
                         'ephemeris: 1772.000000 + E × 6.798080 (QATS 1.0) → 1955.546000 + E × 6.797985 (linking 1.0); linked; withheld until 2100-01-01',
            self.ORIGIN: 'added with the ephemeris 1955.546000 + E × 6.797985 (QATS 1.0); confirmed; the origin of the signal; public from now on; '
                         'its eclipse depths and widths stay empty, as it has no light curves yet',
        }
        # a preview says what would change, without a comment, and changes nothing:
        answer = self.post('origin', preview=1, **data)
        self.assertEqual((self.texts(answer), 'state' in answer), (changes, False))
        self.assertEqual(self.dispositions(), {self.TARGET: 'confirmed', self.STAGED: 'staged'})
        self.assertFalse(SharedSignal.objects.exists() or DispositionEntry.objects.exists() or HistoryEntry.objects.exists())

        answer = self.post('origin', reason='Only it fades.', attribution=' A. Colleague ', reference='priv. comm.', **data)
        self.assertEqual(self.texts(answer), changes)
        self.assertEqual(self.dispositions(), {self.TARGET: 'false_positive', self.STAGED: 'false_positive', self.ORIGIN: 'confirmed*'})
        for eb in EB.objects.all():
            entry = eb.disposition_log.first()
            self.assertEqual((entry.reason, entry.attribution, entry.reference, entry.user), ('Only it fades.', 'A. Colleague', 'priv. comm.', self.user))
        self.fit_geometry.assert_not_called()

        # another origin, which has the signal already:
        self.assertEqual(self.texts(self.post('origin', star=self.TARGET, reason='No, it is this one.')), {
            self.TARGET: 'false positive → confirmed; the origin of the signal; its eclipse depths and widths stay empty, as it has no light curves yet',
            self.STAGED: 'stays false positive; withheld until 2100-01-01',
            self.ORIGIN: 'confirmed → false positive; not the origin anymore',
        })

    def test_use_an_ephemeris(self):
        def used_by(ephemeris):
            stars = self.client.get(self.url('triage_api')).json()['stars']
            return next(found['used_by'] for star in stars for found in star['ephemerides'] if found['id'] == ephemeris.pk)

        refined = Ephemeris.objects.create(tic=self.tics[self.TARGET], source=self.source, bjd0=1955.5462, period=6.797982)
        changes = {self.TARGET: 'ephemeris: 1955.550000 + E × 6.796690 (QATS 1.0) → 1955.546200 + E × 6.797982 (QATS 1.0)'}
        self.assertEqual((used_by(self.eb.ephemeris), used_by(refined)), ([self.eb.pk], []))
        self.assertEqual(self.texts(self.post('ephemeris', preview=1, ephemeris=refined.pk)), changes)
        self.assertIn('Select an ephemeris', self.post('ephemeris', 400, ephemeris=self.staged.ephemeris.pk)['error'])

        # linked stars get it too, and it can be one of theirs:
        self.post('link', star=self.STAGED)
        changes[self.STAGED] = 'ephemeris: 1772.000000 + E × 6.798080 (QATS 1.0) → 1955.546200 + E × 6.797982 (linking 1.0); withheld until 2100-01-01'
        self.assertEqual(self.texts(self.post('ephemeris', ephemeris=refined.pk)), changes)
        self.assertEqual(used_by(refined), [self.eb.pk, self.staged.pk])
        self.assertEqual(self.texts(self.post('ephemeris', ephemeris=refined.pk)), {})
        self.post('ephemeris', ephemeris=self.staged.ephemeris.pk)
        self.assertEqual(used_by(self.staged.ephemeris), [self.eb.pk, self.staged.pk])

    def test_the_eclipses_of_a_new_origin_are_measured(self):
        self.light_curve(self.ORIGIN, 0.17)
        data = {'star': self.ORIGIN, 'ephemeris': self.better.pk}
        self.assertIn('are measured on its own light curve', self.texts(self.post('origin', preview=1, **data))[self.ORIGIN])
        self.fit_geometry.assert_not_called()
        self.assertIn('are measured on its own light curve', self.texts(self.post('origin', reason='Deeper.', **data))[self.ORIGIN])
        self.fit_geometry.assert_called_once_with(username='curator')

    def test_an_origin_whose_eclipses_cannot_be_measured(self):
        self.light_curve(self.ORIGIN, 0.17)
        self.fit_geometry.side_effect = ValueError('no fit')
        with self.assertLogs(triage.logger, 'ERROR'):
            answer = self.post('origin', star=self.ORIGIN, ephemeris=self.better.pk, reason='Deeper.')
        self.assertIn('could not be measured (no fit)', self.texts(answer)[self.ORIGIN])
        self.assertEqual(self.dispositions()[self.ORIGIN], 'confirmed*')

    def test_the_target_as_the_origin(self):
        answer = self.post('origin', star=self.TARGET, also=[self.STAGED], reason='Its own.')
        self.assertTrue(self.texts(answer)[self.TARGET].startswith('stays confirmed; linked; the origin of the signal'))
        self.assertEqual(self.dispositions(), {self.TARGET: 'confirmed*', self.STAGED: 'false_positive'})

    def test_refusals(self):
        others = self.add(self.FAR, 1955.0, 2.5, Disposition.CANDIDATE)
        for action, data, message in (
            ('nothing', {}, 'There is no such action.'),
            ('link', {'star': 7}, 'TIC 7 is not in the database yet; add it first.'),
            ('link', {'star': self.TARGET}, 'cannot be linked to its own star'),
            ('link', {'star': self.STAGED, 'eb': others.pk}, f'Select a signal of TIC {self.TARGET}.'),
            ('link', {'star': self.STAGED, 'ephemeris': 'x'}, 'Select an ephemeris.'),
            ('link', {}, 'is not in the database yet'),
            ('unlink', {'eb': self.eb.pk}, 'not linked anymore'),
            ('unlink', {'eb': others.pk}, 'not linked anymore'),
            ('origin', {'star': self.STAGED, 'reason': ' '}, 'cannot be blank'),
            ('origin', {'star': self.STAGED, 'reason': 'Mail from someone@example.org.'}, 'cannot contain an email address'),
            ('ephemeris', {'ephemeris': self.better.pk}, f'Select an ephemeris of TIC {self.TARGET}, or of a star that is linked to it.'),
        ):
            with self.subTest(action=action, data=data):
                self.assertIn(message, self.post(action, 400, **data)['error'])
        self.assertFalse(SharedSignal.objects.exists() or DispositionEntry.objects.exists() or HistoryEntry.objects.exists())

    def test_disposition(self):
        answer = self.post('disposition', disposition='staged', release_date='2100-02-01', reason='Waits for the paper.')
        self.assertEqual(self.texts(answer), {self.TARGET: 'confirmed → staged; release date: none → 2100-02-01; withheld until 2100-02-01'})
        answer = self.post('disposition', disposition='candidate', reason='Look again.')
        self.assertEqual(self.texts(answer), {self.TARGET: 'staged → candidate; release date: 2100-02-01 → none; public from now on'})
        self.assertEqual(self.texts(self.post('disposition', disposition='candidate', reason='Still.')), {self.TARGET: 'stays candidate'})


class EBGeometryTests(TestCase):
    """Fitting the geometric models to the syndicated light curve of an EB."""

    BJD0, PERIOD = 1500.0, 2.5

    @classmethod
    def setUpTestData(cls):
        cls.tic = TIC.objects.create(tess_id=123456789)
        source = EphemerisSource.objects.create(model='manual', author='A. Curator')
        ephemeris = Ephemeris.objects.create(tic=cls.tic, source=source, bjd0=cls.BJD0, period=cls.PERIOD, period_uncert=1e-5)
        cls.eb = EB.objects.create(tic=cls.tic, signal_id=1, disposition=Disposition.CONFIRMED, ephemeris=ephemeris)

    def setUp(self):
        base_dir = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(contextlib.chdir(base_dir))
        os.makedirs('static/catalog/lc_data')
        self.path = 'static/catalog/lc_data/tic0123456789.fits'

    def syndicate(self, starts=(1490.0,), **depths):
        """
        A syndicated file with a light curve of the given primary eclipse depth for each provenance, in
        sectors that start at `starts`.
        """
        times = np.concatenate([np.arange(start, start + 25, 0.02) for start in starts])
        phases = backend.bjd2phase(times, self.BJD0, self.PERIOD)
        header = fits.Header()
        header['provs'] = ','.join(depths)
        hdus = [fits.PrimaryHDU(header=header)]
        for provenance, depth in depths.items():
            fluxes = geometry.twogaussian(phases, 'CG12', [1.0, 0.0, depth, 0.02, 0.5, 0.05, 0.02]) + np.random.RandomState(5).normal(0, 0.002, len(times))
            fluxes[::100] = np.nan
            table = Table([times, fluxes, np.full(len(times), 0.002)], names=('times', 'fluxes', 'ferrs'), meta={'extname': provenance})
            hdus.append(fits.table_to_hdu(table))
        fits.HDUList(hdus).writeto(self.path)

    def test_fills_in_both_models(self):
        self.syndicate(QLP=0.1, VU_FFIEB=0.2)
        self.assertEqual(self.eb.fit_geometry(username='curator'), ['polyfit', '2gaussian'])
        eb = EB.objects.get(pk=self.eb.pk)
        self.assertAlmostEqual(eb.prim_depth_2g, 0.2, places=2)  # from VU_FFIEB, which comes before QLP
        self.assertAlmostEqual(eb.sec_depth_2g, 0.05, places=2)
        self.assertAlmostEqual(eb.sec_pos_2g, 0.5, places=2)
        self.assertAlmostEqual(eb.sec_pos_pf, 0.5, places=2)
        self.assertTrue(eb.in_catalog)
        entry = eb.history.get()
        self.assertEqual(entry.description, 'geometric parameters for polyfit and 2gaussian updated from VU_FFIEB in all available sectors.')
        self.assertEqual(entry.username, 'curator')

    def test_keeps_the_values_of_a_model_that_has_them(self):
        self.syndicate(QLP=0.1)
        EB.objects.filter(pk=self.eb.pk).update(prim_width_pf=0.123, prim_depth_pf=0.4)
        self.eb.refresh_from_db()
        self.assertEqual(self.eb.fit_geometry(), ['2gaussian'])
        self.assertEqual(self.eb.history.get().description, 'geometric parameters for 2gaussian updated from QLP in all available sectors.')
        self.eb.refresh_from_db()
        self.assertEqual((self.eb.prim_width_pf, self.eb.sec_width_pf), (0.123, None))
        self.assertAlmostEqual(self.eb.prim_depth_2g, 0.1, places=2)
        self.assertEqual(self.eb.fit_geometry(), [])
        self.assertEqual(self.eb.history.count(), 1)

        self.assertEqual(self.eb.fit_geometry(force_overwrite=True), ['polyfit', '2gaussian'])
        self.assertNotEqual(self.eb.prim_width_pf, 0.123)
        self.assertEqual(self.eb.history.last().description, 'geometric parameters for polyfit and 2gaussian updated from QLP in all available sectors.')

    def test_provenance_can_be_chosen(self):
        self.syndicate(QLP=0.1, VU_FFIEB=0.2)
        self.eb.fit_geometry(provenance='QLP')
        self.assertAlmostEqual(self.eb.prim_depth_2g, 0.1, places=2)
        with self.assertRaises(ValueError):
            self.eb.fit_geometry(provenance='T16', force_overwrite=True)

    def add_sectors(self):
        """Sectors 26 and 27, with their real dates."""
        for sector_id, start, end in ((26, date(2020, 6, 8), date(2020, 7, 4)), (27, date(2020, 7, 4), date(2020, 7, 30))):
            sector = make_sector(sector_id)
            Sector.objects.filter(pk=sector.pk).update(date_start=start, date_end=end)

    def test_sectors_can_be_chosen(self):
        self.add_sectors()
        # as in the real data, sector 26 ends at 2035.1 and sector 27 starts at 2036.3; the second one has deeper eclipses:
        self.syndicate(starts=(2010.1, 2036.3), QLP=0.1)
        with fits.open(self.path, mode='update') as hdus:
            data = hdus['QLP'].data
            data['fluxes'] = np.where(data['times'] > 2036, 1 - 3 * (1 - data['fluxes']), data['fluxes'])
        for sectors, depth, text in (([26], 0.1, 'sector 26'), (iter([27]), 0.3, 'sector 27'), (range(26, 28), 0.2, 'sectors 26-27'), (None, 0.2, 'all available sectors')):
            with self.subTest(text=text):
                self.eb.fit_geometry(sectors=sectors, force_overwrite=True)
                self.assertAlmostEqual(self.eb.prim_depth_2g, depth, delta=0.03)
                self.assertEqual(self.eb.history.last().description, f'geometric parameters for polyfit and 2gaussian updated from QLP in {text}.')

    def test_next_provenance_is_used_if_the_first_does_not_have_the_sectors(self):
        self.add_sectors()
        self.syndicate(starts=(2010.1,), QLP=0.1, VU_FFIEB=0.2)
        with fits.open(self.path, mode='update') as hdus:
            hdus['VU_FFIEB'].data['times'] += 1000
        self.eb.fit_geometry(sectors=[26])
        self.assertAlmostEqual(self.eb.prim_depth_2g, 0.1, places=2)
        self.assertIn('updated from QLP in sector 26.', self.eb.history.get().description)
        with self.assertRaisesMessage(ValueError, 'no usable VU_FFIEB light curve from these times'):
            self.eb.fit_geometry(provenance='VU_FFIEB', sectors=[26], force_overwrite=True)

    def test_sectors_have_to_be_in_the_table(self):
        self.add_sectors()
        self.syndicate(QLP=0.1)
        for sectors, message in ((range(24, 28), 'sectors 24-25 not in the sector table'), ([], 'no sectors given')):
            with self.assertRaisesMessage(ValueError, message):
                self.eb.fit_geometry(sectors=sectors)
        self.assertFalse(self.eb.history.exists())
        self.assertEqual(Sector.describe([5, 1, 2, 3, 9, 10]), 'sectors 1-3, 5, 9-10')
        self.assertEqual(Sector.describe([5, 1, 2, 3, 9, 10], label=False), '1-3, 5, 9-10')

    def test_nothing_to_fit(self):
        with self.assertRaises(FileNotFoundError):
            self.eb.fit_geometry()
        self.syndicate(QLP=0.1)
        self.eb.ephemeris = None
        with self.assertRaises(ValueError):
            self.eb.fit_geometry()
        self.assertFalse(self.eb.history.exists())


class BokehJSTests(SimpleTestCase):
    """What the ephemerides and TIC pages rely on in BokehJS, which a Bokeh upgrade can change."""

    def test_bokehjs_has_the_webgl_script(self):
        # without it, the plots are drawn without WebGL, which takes seconds for large light curves:
        for page in ('ephem.html', 'details.html'):
            with self.subTest(page=page), open(f'catalog/templates/catalog/{page}') as f:
                scripts = re.findall(r'<script src="/static/bokeh/([^"]+)">', f.read())
                self.assertIn('bokeh-gl.min.js', scripts)
                for script in scripts:
                    self.assertTrue(os.path.exists(os.path.join(bokehjs_path(), 'js', script)), script)

    def test_bokehjs_still_has_the_markup_the_toolbar_style_relies_on(self):
        with open(os.path.join(bokehjs_path(), 'js', 'bokeh.min.js')) as f:
            bokehjs = f.read()
        # the toolbar's buttons are .bk-OnOffButton and .bk-ClickButton elements, .bk-active when
        # selected, with their icons drawn in --bokeh-icon-color and offset by --button-border:
        for markup in ('"OnOffButton"', '"ClickButton"', '"bk-active"', '--bokeh-icon-color', '--button-border'):
            self.assertIn(markup, bokehjs)


def write_fits(path, lcs, spds=(), empty=(), placeholders=(), missing=(), points=50):
    """
    A syndicated FITS file that lists the provenances in lcs, with light curves of `points` points; empty ones
    for those in empty, the one-row placeholders of older versions for those in placeholders, and none
    for those in missing. Periodograms are attached for the provenances in spds.
    """
    header = fits.Header()
    header['provs'] = ','.join(lcs)
    hdus = [fits.PrimaryHDU(header=header)]
    for provenance in lcs:
        if provenance in missing:
            continue
        if provenance in placeholders:
            columns = [[np.nan], [np.nan], [np.nan]]
        else:
            times = np.linspace(0.0, 10.0, 0 if provenance in empty else points)
            columns = [times, np.sin(times), np.full(len(times), 0.01)]
        hdus.append(fits.table_to_hdu(Table(columns, names=('times', 'fluxes', 'ferrs'), meta={'extname': provenance})))
    for provenance in spds:
        hdus.append(fits.table_to_hdu(Table([np.linspace(0.1, 5.0, 20), np.ones(20)], names=('periods', 'powers'), meta={'extname': provenance+'-SPD'})))
    fits.HDUList(hdus).writeto(path, overwrite=True)


def fake_provenance(name, empty=()):
    """A provenance whose light curve has 5 points, or none if its name is in empty, without MAST."""
    points = 0 if name in empty else 5
    provenance = mock.Mock(lc=lambda tic, files: [np.linspace(0.0, 1.0, points), np.ones(points), np.full(points, 0.01)])
    provenance.name = name
    return provenance


def fits_tables(path):
    """The number of rows in each table of the FITS file at path, by extension name."""
    with fits.open(path) as hdul:
        return {hdu.name: len(hdu.data) for hdu in hdul[1:]}


class PlottedProvenancesTests(TestCase):
    """The TIC and triage pages show the provenances that have been syndicated, not all that MAST has."""

    @classmethod
    def setUpTestData(cls):
        cls.tic = TIC.objects.create(tess_id=123456789)
        for name in ('QLP', 'T16', 'TESS-SPOC', 'VU_FFIEB'):
            cls.tic.provenances.add(Provenance.objects.create(name=name))
        EB.objects.create(tic=cls.tic, signal_id=1, disposition=Disposition.CONFIRMED)
        cls.user = User.objects.create_user('curator')

    def setUp(self):
        self.base_dir = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(override_settings(BASE_DIR=self.base_dir))
        self.data_dir = os.path.join(self.base_dir, 'static', 'catalog', 'lc_data')
        os.makedirs(self.data_dir)
        for name in ('load_data', 'syndicated_provenances'):
            self.enterContext(mock.patch.object(backend, name, functools.partial(getattr(backend, name), data_dir=self.data_dir)))

    def syndicate(self, *names, **options):
        write_fits(os.path.join(self.data_dir, 'tic0123456789.fits'), names, **options)

    def page(self, address='0123456789'):
        """The page, the provenances to choose from, and the one that is plotted."""
        response = self.client.get(f'/{address}')
        self.assertEqual(response.status_code, 200)
        options = re.findall(r'<option (selected)?>([\w-]+)</option>', response.content.decode())
        plotted = [name for selected, name in options if selected]
        self.assertEqual('lightcurves' in response.context, bool(plotted))
        return response, [name for _, name in options], plotted

    def test_only_syndicated_provenances_are_shown(self):
        self.syndicate('VU_FFIEB')
        self.assertEqual(self.page()[1:], (['VU_FFIEB'], ['VU_FFIEB']))
        # the others follow as they are syndicated; the page opens with the preferred one:
        self.syndicate('QLP', 'VU_FFIEB')
        self.assertEqual(self.page()[1:], (['VU_FFIEB', 'QLP'], ['VU_FFIEB']))
        self.syndicate('QLP', 'TESS-SPOC', 'VU_FFIEB')
        self.assertEqual(self.page()[1:], (['TESS-SPOC', 'VU_FFIEB', 'QLP'], ['TESS-SPOC']))
        self.assertEqual(self.tic.provenances.count(), 4)  # still known, for the next syndication

    def test_provenances_without_data_are_not_shown(self):
        self.syndicate('QLP', 'T16', 'TESS-SPOC', 'VU_FFIEB', empty=['VU_FFIEB'], placeholders=['TESS-SPOC'], missing=['QLP'])
        self.assertEqual(self.page()[1:], (['T16'], ['T16']))

    def test_the_address_can_name_a_provenance(self):
        self.syndicate('VU_FFIEB', 'QLP')
        for address in ('0123456789.QLP', '0123456789.QLP.01'):
            with self.subTest(address=address):
                self.assertEqual(self.page(address)[2], ['QLP'])
        response, _, plotted = self.page('0123456789.T16')
        self.assertEqual(plotted, [])
        self.assertContains(response, 'TIC 0123456789 has no syndicated T16 light curves to show.', html=False)

    def test_nothing_to_show(self):
        response, *shown = self.page()
        self.assertEqual(shown, [[], []])
        self.assertContains(response, 'The light curves of TIC 0123456789 have not been syndicated yet.')
        self.assertNotContains(response, 'bokeh')
        self.syndicate('QLP', empty=['QLP'])  # MAST had no usable light curves
        self.assertContains(self.page()[0], 'TIC 0123456789 has no syndicated light curves to show.')

    def test_the_plots_are_of_the_signal_that_the_address_names(self):
        self.syndicate('QLP', spds=['QLP'])
        source = EphemerisSource.objects.create(model='pipeline', author='pipeline')
        ephemeris = Ephemeris.objects.create(tic=self.tic, source=source, bjd0=1326.5, period=2.5)
        EB.objects.create(tic=self.tic, signal_id=2, ephemeris=ephemeris)
        EB.objects.create(tic=self.tic, signal_id=3, ephemeris=Ephemeris.objects.create(tic=self.tic, source=source, bjd0=None, period=3.5))
        for signal, expected in ((1, (None, None)), (2, (1326.5, 2.5)), (3, (0.0, 3.5)), (4, (None, None))):
            with self.subTest(signal=signal):
                config = self.page(f'0123456789.{signal:02d}')[0].context['lightcurves']
                self.assertEqual((config['signal'], config['bjd0'], config['period']), (signal, *expected))

        # the data come from the addresses in it, and switching the provenance leads to the same page:
        self.assertEqual(self.client.get(config['lightcurve_url'].replace('PROVENANCE', 'QLP')).status_code, 200)
        self.assertEqual(len(self.client.get(config['periodogram_url'].replace('PROVENANCE', 'QLP')).json()['power']), 20)
        self.assertEqual(self.client.get(config['page_url'].replace('PROVENANCE', 'QLP')).context['signal_id'], 4)

    def test_the_plots_have_what_the_script_looks_for(self):
        self.syndicate('QLP')
        html = self.page()[0].content.decode()
        self.assertEqual(html.count('"output_backend":"webgl"'), 3)
        with open('catalog/static/catalog/lightcurves.js') as f:
            script = f.read()
        names = set(re.findall(r"(?:model|setRange)\('([\w-]+)'", script))
        self.assertEqual(len(names), 12)
        for name in names:
            self.assertIn(f'"name":"{name}"', html)
        for element in re.findall(r"getElementById\('([\w-]+)'\)", script):
            self.assertIn(f'id="{element}"', html)

    def test_a_periodogram_with_nans_is_not_served(self):
        self.syndicate('QLP', spds=['QLP'])
        spd = Table([[1.0, 2.0], [np.nan, 1.0]], names=('periods', 'powers'))
        with mock.patch.object(backend, 'load_data', lambda *args, **kwargs: {'QLP': spd}):
            self.assertEqual(self.client.get(reverse('periodogram', kwargs={'tess_id': 123456789, 'provenance': 'QLP'})).status_code, 404)

    def test_unknown_tic(self):
        self.assertContains(self.client.get('/0000000005'), 'This TESS ID is not in the catalog.')

    def test_triage(self):
        self.syndicate('VU_FFIEB', 'QLP')
        self.client.force_login(self.user)
        response = self.client.get(reverse('triage', kwargs={'tess_id': 123456789}))
        self.assertEqual(response.context['config']['state']['stars'][0]['provenances'], ['VU_FFIEB', 'QLP'])

    def test_ephemerides_page_opens_with_the_same_one(self):
        self.assertEqual(provenances.by_preference(['QLP', 'VU_FFIEB', 'T16']), ['VU_FFIEB', 'QLP', 'T16'])
        self.assertEqual(provenances.by_preference(['QLP', 'VU_FFIEB', 'TESS-SPOC'])[0], 'TESS-SPOC')
        self.assertEqual(provenances.by_preference([]), [])


class LightCurvePagesTests(TestCase):
    """The ephemerides and triage pages, and syndication, with the FITS files in a temporary directory."""

    @classmethod
    def setUpTestData(cls):
        cls.tic = TIC.objects.create(tess_id=123456789)
        cls.tic.provenances.add(Provenance.objects.create(name='SPOC'), Provenance.objects.create(name='QLP'))
        cls.user = User.objects.create_user('curator', first_name='Ann', last_name='Curator')

    def setUp(self):
        self.data_dir = self.enterContext(tempfile.TemporaryDirectory())
        self.fits_file = os.path.join(self.data_dir, 'tic0123456789.fits')
        load_data = backend.load_data
        self.enterContext(mock.patch.object(backend, 'load_data', lambda *args, **kwargs: load_data(*args, data_dir=self.data_dir, **kwargs)))
        self.client.force_login(self.user)  # the ephemerides page is for curators

    def ephem_page(self):
        response = self.client.get(reverse('ephemeris_inspector', kwargs={'tess_id': self.tic.tess_id}))
        self.assertEqual(response.status_code, 200)
        return response

    def test_ephem_page_asks_to_log_in(self):
        self.client.logout()
        url = reverse('ephemeris_inspector', kwargs={'tess_id': self.tic.tess_id})
        self.assertRedirects(self.client.get(url), f'{reverse("login")}?next={url}')

    def test_unknown_tic_is_not_found(self):
        self.assertEqual(self.client.get(reverse('ephemeris_inspector', kwargs={'tess_id': 5})).status_code, 404)
        self.assertEqual(self.client.get(reverse('triage', kwargs={'tess_id': 5})).status_code, 404)

    def test_ephem_page_asks_for_syndication(self):
        self.assertContains(self.ephem_page(), 'have not been syndicated yet')

    def test_ephem_page_with_every_provenance_and_periodogram(self):
        write_fits(self.fits_file, ['SPOC', 'QLP'], spds=['SPOC', 'QLP'])
        script = self.ephem_page().context['bokeh_script']
        self.assertIn('"QLP"', script)
        self.assertIn('"SPOC"', script)

    def test_ephem_page_with_a_stale_file(self):
        # syndicated before SPOC was added to the database, and without periodograms:
        write_fits(self.fits_file, ['QLP'])
        script = self.ephem_page().context['bokeh_script']
        self.assertIn('"QLP"', script)
        self.assertNotIn('"SPOC"', script)
        self.assertIn('TIC 123456789 periodogram (QLP: none stored, run Lomb-Scargle)', script)

    def test_ephem_page_draws_with_webgl(self):
        write_fits(self.fits_file, ['SPOC'], spds=['SPOC'])
        self.assertEqual(self.ephem_page().context['bokeh_script'].count('"output_backend":"webgl"'), 3)

    def test_ephem_page_loads_the_light_curve_on_switching(self):
        # only the first provenance's light curve comes with the page, however many there are:
        sizes = []
        for names in (['SPOC'], ['SPOC', 'QLP', 'TASOC', 'T16']):
            write_fits(self.fits_file, names, points=5000)
            script = self.ephem_page().context['bokeh_script']
            self.assertIn('TIC 123456789 timeseries (SPOC)', script)
            self.assertIn('/api/tic/123456789/lightcurve/PROVENANCE', script)
            sizes.append(len(script))
        self.assertLess(sizes[1] - sizes[0], 1000)

    def test_ephem_page_draws_many_points_see_through(self):
        for points, opacity in ((50, 0.8), (20_000, 0.4), (99_999, 0.4), (100_000, 0.15)):
            with self.subTest(points=points):
                write_fits(self.fits_file, ['SPOC'], points=points)
                script = self.ephem_page().context['bokeh_script']
                self.assertIn(f'"fill_alpha":{{"type":"value","value":{opacity}}}', script)

    def test_ephem_page_loads_the_periodogram_on_switching(self):
        # only the first provenance's periodogram comes with the page; the others are fetched:
        write_fits(self.fits_file, ['SPOC', 'QLP'], spds=['SPOC', 'QLP'])
        script = self.ephem_page().context['bokeh_script']
        self.assertIn('TIC 123456789 periodogram (SPOC)', script)
        self.assertIn('/api/tic/123456789/periodogram/PROVENANCE', script)

    def test_ephem_page_sets_the_period_from_the_periodogram(self):
        # a click, or a drag with Set period selected (box zoom is, to begin with), sets the period;
        # a drag can start at once, or after the mouse is held still:
        write_fits(self.fits_file, ['SPOC'], spds=['SPOC'])
        script = self.ephem_page().context['bokeh_script']
        for event in ('"tap"', '"panstart"', '"pan"', '"press"', '"mousemove"', '"pressup"', '"mouseleave"'):
            self.assertIn(event, script)
        self.assertIn('Set period: drag across the periodogram', script)
        self.assertIn('period.value = cb_obj.x', script)

    def test_ephem_page_pans_the_periodogram_to_half_and_double_the_period(self):
        # the buttons change the period, and pan a zoomed-in periodogram to it, keeping its zoom:
        write_fits(self.fits_file, ['SPOC'], spds=['SPOC'])
        script = self.ephem_page().context['bokeh_script']
        self.assertIn('period.value *= factor', script)
        self.assertIn('fig.x_range.setv({start: start, end: start + width})', script)

    def test_ephem_page_shifts_t0_by_dragging_the_phase_plot(self):
        # a drag with Shift t0 selected (as it is to begin with) slides the light curve, and t0 with it:
        write_fits(self.fits_file, ['SPOC'], spds=['SPOC'])
        script = self.ephem_page().context['bokeh_script']
        self.assertIn('Shift t0: drag the light curve sideways', script)
        self.assertIn('tool.tags = [cb_obj.event_name, ...([cb_obj.x, t0.value])]', script)
        self.assertIn('let value = start - (cb_obj.x - phase) * P', script)

    def test_ephem_page_phases_only_the_time_range_of_the_light_curve_plot(self):
        # zooming in on part of the light curve leaves only that part in the phase plot, as in the
        # data the Lomb-Scargle button runs on; the phases follow the range, and the data shown:
        write_fits(self.fits_file, ['SPOC'], spds=['SPOC'])
        script = self.ephem_page().context['bokeh_script']
        self.assertIn('const start = time_range.start ?? -Infinity, end = time_range.end ?? Infinity;', script)
        for change in ('"change:start"', '"change:end"', '"change:data"'):
            self.assertIn(change, script)

    def test_ephem_page_styles_every_toolbar(self):
        write_fits(self.fits_file, ['SPOC'], spds=['SPOC'])
        script = self.ephem_page().context['bokeh_script']
        self.assertIn('.bk-active, .bk-active:hover', script)
        for tooltip in ('Pan: drag', 'Box zoom: drag', 'Wheel zoom: scroll', 'Save the plot', 'Reset the view', 'Hover: show', 'Crosshair: draw'):
            self.assertIn(tooltip, script)

    def light_curve(self, provenance, tess_id=123456789):
        return self.client.get(reverse('lightcurve', kwargs={'tess_id': tess_id, 'provenance': provenance}))

    def test_light_curve_endpoint(self):
        write_fits(self.fits_file, ['SPOC', 'QLP', 'T16', 'TGLC'], empty=['QLP'], placeholders=['T16'], missing=['TGLC'])
        self.client.logout()  # it is public
        response = self.light_curve('SPOC')
        self.assertEqual((response.status_code, response['Content-Type'], len(response.content)), (200, 'application/octet-stream', 50 * 12))
        times = np.linspace(0.0, 10.0, 50)
        np.testing.assert_array_equal(np.frombuffer(response.content, '<f8', 50), times)
        np.testing.assert_array_equal(np.frombuffer(response.content, '<f4', 50, offset=50 * 8), np.sin(times).astype('f4'))

        # an empty one, a placeholder, one missing from the file, one not listed in it, a TIC never syndicated:
        for provenance, tess_id in (('QLP', 123456789), ('T16', 123456789), ('TGLC', 123456789), ('CDIPS', 123456789), ('SPOC', 5)):
            with self.subTest(provenance=provenance, tess_id=tess_id):
                response = self.light_curve(provenance, tess_id)
                self.assertEqual((response.status_code, response.json()), (404, {'error': f'TIC {tess_id} has no {provenance} light curve'}))

    def periodogram(self, provenance, tess_id=123456789):
        response = self.client.get(reverse('periodogram', kwargs={'tess_id': tess_id, 'provenance': provenance}))
        return response.status_code, response.json()

    def test_periodogram_endpoint(self):
        write_fits(self.fits_file, ['SPOC', 'QLP'], spds=['SPOC'])
        status, data = self.periodogram('SPOC')
        self.assertEqual((status, list(data)), (200, ['period', 'power']))
        np.testing.assert_allclose(data['period'], np.linspace(0.1, 5.0, 20))
        self.assertEqual(data['power'], [1.0] * 20)

        # no periodogram stored, a provenance the file lacks, a TIC never syndicated:
        for provenance, tess_id in (('QLP', 123456789), ('TGLC', 123456789), ('SPOC', 5)):
            with self.subTest(provenance=provenance, tess_id=tess_id):
                status, data = self.periodogram(provenance, tess_id)
                self.assertEqual(status, 404)
                self.assertEqual(data['error'], f'TIC {tess_id} has no stored {provenance} periodogram')

    def add_ephem(self, tess_id=123456789, **changes):
        """Commits an ephemeris as the ephemerides page does."""
        self.client.force_login(self.user)
        response = self.client.post(reverse('add_ephemeris'), {
            'tess_id': tess_id, 't0': 1325.5, 'period': 2.25, 'model': 'manual',
            'version': 'n/a', 'reference': 'none', 'attribution': 'self', **changes,
        }, content_type='application/json')
        return response.status_code, response.json()

    def test_ephem_add_refuses_a_bad_period_or_t0(self):
        for changes, message in (
            ({'period': 0}, 'the period must be positive.'), ({'period': -0.0159}, 'the period must be positive.'),
            ({'period': None}, 'period must be a number.'), ({'period': 'abc'}, 'period must be a number.'), ({'t0': None}, 't0 must be a number.'),
        ):
            with self.subTest(**changes):
                self.assertEqual(self.add_ephem(**changes), (400, {'status': 'failure', 'error': message}))
        self.assertFalse(Ephemeris.objects.exists())

    def refine(self, **query):
        query = {'provenance': 'SPOC', 'bjd0': 1330.2, 'period': 3.003, **query}
        response = self.client.get(reverse('refine_ephemeris', kwargs={'tess_id': self.tic.tess_id}), query)
        return response.status_code, response.json()

    def test_refine(self):
        # the period changes after the first 100 days, so that the times that are used show:
        times = 1300 + np.arange(0, 200, 0.02)
        phases = np.where(times < 1400, (times - 1330) / 3, (times - 1330) / 3.01)
        fluxes = 1 - 0.1 * np.exp(-0.5 * ((phases - np.round(phases)) / 0.02) ** 2)
        with mock.patch.object(backend, 'load_data', return_value={'SPOC': {'times': times, 'fluxes': fluxes}}) as load_data:
            for query, period in (({'end': 1400}, 3), ({'start': 1400, 'end': 1500}, 3.01)):
                with self.subTest(**query):
                    status, data = self.refine(**query)
                    self.assertEqual((status, set(data)), (200, {'bjd0', 'period', 'uncertainty'}))
                    self.assertAlmostEqual(data['period'], period, places=4)
        load_data.assert_called_with(self.tic.tess_id, provenance='SPOC')
        self.assertFalse(Ephemeris.objects.exists())  # that takes a commit

    def test_refine_when_it_cannot(self):
        missing = (404, {'error': 'there is no such light curve'})
        self.assertEqual(self.refine(), missing)  # not syndicated
        write_fits(self.fits_file, ['SPOC'])
        self.assertEqual(self.refine(provenance='QLP'), missing)
        self.assertEqual(self.refine(period=1000), (400, {'error': 'there have to be at least two periods of data'}))
        for query in ({'period': 0}, {'period': 'nan'}, {'bjd0': ''}, {'end': 'x'}):
            with self.subTest(**query):
                self.assertEqual(self.refine(**query), (400, {'error': 'bjd0 and period must be given, and all values must be numbers'}))
        self.client.logout()
        response = self.client.get(reverse('refine_ephemeris', kwargs={'tess_id': self.tic.tess_id}))
        self.assertEqual(response.status_code, 302)

    def test_ephem_page_refines(self):
        write_fits(self.fits_file, ['SPOC'])
        self.assertIn('/api/tic/123456789/refine', self.ephem_page().context['bokeh_script'])

    def test_ephem_add(self):
        self.assertEqual(self.add_ephem(), (200, {'status': 'success', 'created': True}))
        ephem = Ephemeris.objects.get(tic=self.tic)
        self.assertEqual((ephem.bjd0, ephem.period, ephem.source.author), (1325.5, 2.25, 'Ann Curator'))

    def test_ephem_add_twice_stores_one(self):
        self.add_ephem()
        self.assertEqual(self.add_ephem(), (200, {'status': 'success', 'created': False}))
        self.assertEqual(Ephemeris.objects.filter(tic=self.tic).count(), 1)

    def test_ephem_add_for_an_unknown_tic(self):
        status, data = self.add_ephem(tess_id=5)
        self.assertEqual((status, data['status']), (400, 'failure'))
        self.assertFalse(Ephemeris.objects.exists())

    def post_syndicate(self, **data):
        self.client.force_login(self.user)
        response = self.client.post(reverse('syndicate_data'), {'tess_id': self.tic.tess_id, **data})
        return response, [(m.level_tag, m.message) for m in get_messages(response.wsgi_request)]

    @mock.patch.object(TIC, 'attach_spds_to_data')
    @mock.patch.object(TIC, 'syndicate_data')
    def test_syndicate_button_without_a_referer(self, syndicate_data, attach_spds_to_data):
        response, messages = self.post_syndicate(force_overwrite='False')
        self.assertRedirects(response, reverse('details', kwargs={'tess_id': self.tic.tess_id}), fetch_redirect_response=False)
        self.assertEqual(messages, [('success', 'TIC 123456789: data syndicated.')])
        self.assertEqual(syndicate_data.call_args.kwargs['force_overwrite'], False)

        self.post_syndicate(force_overwrite='true')
        self.assertEqual(syndicate_data.call_args.kwargs['force_overwrite'], True)

    @mock.patch.object(TIC, 'syndicate_data', side_effect=AstroqueryTimeout('Timeout limit of 60 exceeded.'))
    def test_syndicate_button_when_mast_does_not_answer(self, syndicate_data):
        response, messages = self.post_syndicate()
        self.assertEqual(response.status_code, 302)
        self.assertEqual(messages, [('error', (
            'TIC 123456789: MAST did not deliver the light curves (Timeout limit of 60 exceeded.). '
            'The files downloaded so far are kept, so syndicating again later continues where this stopped.'
        ))])

    def syndicate(self, empty=(), force_overwrite=False):
        """Syndicates the TIC; returns the provenances read anew, and the rows of each table in the file."""
        with mock.patch('catalog.provenances.get_provenance', side_effect=lambda name: fake_provenance(name, empty)) as get_provenance:
            backend.syndicate_data(self.tic, dest_dir=self.data_dir, force_overwrite=force_overwrite)
        return sorted(call.args[0] for call in get_provenance.call_args_list), fits_tables(self.fits_file)

    def test_light_curves_are_read_from_the_files_just_downloaded(self):
        provenance = fake_provenance('SPOC')
        provenance.download.return_value = ['s1_lc.fits', 's2_lc.fits']
        provenance.lc = mock.Mock(side_effect=provenance.lc)
        with mock.patch('catalog.provenances.get_provenance', return_value=provenance):
            backend.syndicate_data(self.tic, dest_dir=self.data_dir)
        self.assertEqual(provenance.lc.call_args_list, [mock.call(tic=self.tic, files=['s1_lc.fits', 's2_lc.fits'])] * 2)  # SPOC and QLP

    def test_prefer_local_asks_mast_only_for_what_is_not_there(self):
        fakes = {name: fake_provenance(name) for name in ('SPOC', 'QLP')}
        for name, provenance in fakes.items():
            provenance.local_files = mock.Mock(return_value=['local_lc.fits'] if name == 'SPOC' else [])
            provenance.download.return_value = ['downloaded_lc.fits']
            provenance.lc = mock.Mock(side_effect=provenance.lc)
        for prefer_local, spoc in ((True, 'local_lc.fits'), (False, 'downloaded_lc.fits')):
            with self.subTest(prefer_local=prefer_local), mock.patch('catalog.provenances.get_provenance', side_effect=fakes.get):
                backend.syndicate_data(self.tic, dest_dir=self.data_dir, force_overwrite=True, prefer_local=prefer_local)
                self.assertEqual(fakes['SPOC'].download.called, not prefer_local)
                self.assertEqual(fakes['SPOC'].lc.call_args, mock.call(tic=self.tic, files=[spoc]))
                self.assertEqual(fakes['QLP'].lc.call_args, mock.call(tic=self.tic, files=['downloaded_lc.fits']))

    def test_up_to_date_file_is_kept(self):
        write_fits(self.fits_file, ['QLP', 'SPOC'])
        self.assertEqual(self.syndicate(), ([], {'QLP': 50, 'SPOC': 50}))

    def test_new_provenance_is_added_to_the_file(self):
        # only SPOC, which the file lacks, is read; QLP's light curve and periodogram are kept:
        write_fits(self.fits_file, ['QLP'], spds=['QLP'])
        self.assertEqual(self.syndicate(), (['SPOC'], {'QLP': 50, 'SPOC': 5, 'QLP-SPD': 20}))
        with fits.open(self.fits_file) as hdul:
            self.assertEqual(set(hdul[0].header['PROVS'].split(',')), {'QLP', 'SPOC'})
        self.assertEqual(os.listdir(self.data_dir), ['tic0123456789.fits'])  # written aside, then moved into place

    def test_placeholders_and_missing_light_curves_are_read_again(self):
        # versions before 1.1.3 syndicated a light curve they could not read as a row of NaNs,
        # with a periodogram of it; the periodogram goes, as attach_spds_to_data computes it anew:
        write_fits(self.fits_file, ['QLP', 'SPOC'], spds=['QLP', 'SPOC'], placeholders=['SPOC'])
        self.assertEqual(backend.provenances_to_syndicate(self.tic, dest_dir=self.data_dir), ['SPOC'])
        self.assertEqual(self.syndicate(), (['SPOC'], {'QLP': 50, 'SPOC': 5, 'QLP-SPD': 20}))

        # some older files lack light curves that they list:
        write_fits(self.fits_file, ['QLP', 'SPOC'], missing=['QLP'])
        self.assertEqual(self.syndicate(), (['QLP'], {'QLP': 5, 'SPOC': 50}))

    def test_light_curve_without_data_is_syndicated_as_an_empty_table(self):
        self.assertEqual(self.syndicate(empty=['SPOC']), (['QLP', 'SPOC'], {'QLP': 5, 'SPOC': 0}))
        # it is not downloaded again, unless forced:
        self.assertEqual(self.syndicate(), ([], {'QLP': 5, 'SPOC': 0}))
        self.assertEqual(self.syndicate(force_overwrite=True), (['QLP', 'SPOC'], {'QLP': 5, 'SPOC': 5}))

    def test_provenance_without_files_has_an_empty_light_curve(self):
        times, fluxes, ferrs = provenances.get_provenance('SPOC').lc(tic=self.tic, data_dir=self.data_dir)
        self.assertEqual((len(times), len(fluxes), len(ferrs)), (0, 0, 0))

    def test_empty_light_curve_gets_no_periodogram(self):
        write_fits(self.fits_file, ['QLP', 'SPOC'], spds=['SPOC'], empty=['SPOC'])
        self.tic.attach_spds_to_data(data_dir=self.data_dir)
        tables = fits_tables(self.fits_file)
        self.assertIn('QLP-SPD', tables)
        self.assertNotIn('SPOC-SPD', tables)  # and the old one went

    def test_ephem_page_leaves_out_light_curves_without_data(self):
        # SPOC is empty, and the file lacks TESS-SPOC, which it lists:
        write_fits(self.fits_file, ['SPOC', 'QLP', 'TESS-SPOC'], spds=['QLP'], empty=['SPOC'], missing=['TESS-SPOC'])
        script = self.ephem_page().context['bokeh_script']
        self.assertIn('"options":["QLP"]', script)
        self.assertIn('TIC 123456789 periodogram (QLP)', script)

    def test_ephem_page_without_any_light_curve_data(self):
        write_fits(self.fits_file, ['SPOC', 'QLP'], empty=['SPOC'], placeholders=['QLP'])
        response = self.ephem_page()
        self.assertIsNone(response.context['bokeh_script'])
        self.assertContains(response, 'None of the light curves that MAST has for TIC 0123456789 has any data to show.')


@override_settings(MAST_ATTEMPTS=3, MAST_RETRY_DELAY=5)
class ProvenanceDownloadTests(SimpleTestCase):
    """Light curve downloads (provenances.Provenance.download), with MAST mocked."""

    def setUp(self):
        self.mast = self.enterContext(mock.patch.object(provenances, '_mast'))
        # as MAST lists them: two 2-min light curves, a 20-s one and a data validation time series:
        names = [
            'tess2018234235059-s0002-0000000123456789-0121-s', 'tess2018206045859-s0001-0000000123456789-0120-s',
            'tess2020186164531-s0027-0000000123456789-0189-a_fast', 'tess2018206190142-s0001-s0002-0000000123456789-00106',
        ]
        self.mast.query_criteria.return_value = Table({
            'obs_collection': ['TESS'] * 4,
            'obs_id': names,
            'dataURL': [f'mast:TESS/product/{name}{end}' for name, end in zip(names, ('_lc.fits', '_lc.fits', '-lc.fits', '_dvt.fits'))],
        })
        self.s1, self.s2 = f'{names[1]}_lc.fits', f'{names[0]}_lc.fits'
        self.sleep = self.enterContext(mock.patch.object(remote.time, 'sleep'))
        self.progress = mock.Mock(spec=Progress)

    @staticmethod
    def manifest(status='COMPLETE', message=None, path='x'):
        return Table({'Local Path': [path], 'Status': [status], 'Message': [message], 'URL': [None]})

    def download(self):
        return provenances.get_provenance('SPOC').download(tess_id=123456789, progress=self.progress)

    def downloaded(self):
        return [call.args[0]['productFilename'][0] for call in self.mast.download_products.call_args_list]

    def test_light_curves_are_downloaded_one_at_a_time(self):
        self.mast.download_products.side_effect = [self.manifest(path='first'), self.manifest(path='second')]
        self.assertEqual(self.download(), ['first', 'second'])
        self.assertEqual(self.downloaded(), [self.s1, self.s2])  # only the 2-min light curves, by sector
        self.assertEqual(self.progress.mock_calls, [
            mock.call.step('Looking up the SPOC light curves at MAST'),
            mock.call.step('Downloading the SPOC light curves', total=2),
            mock.call.advance(0), mock.call.advance(1), mock.call.advance(2),
        ])

    def test_files_are_taken_from_the_observations(self):
        # MAST takes 10 s or more to list the products of an observation, which already names its light curve:
        self.mast.download_products.return_value = self.manifest()
        self.download()
        self.mast.get_product_list.assert_not_called()
        product = self.mast.download_products.call_args_list[0].args[0]
        self.assertEqual(dict(zip(product.colnames, product[0])), {
            'productFilename': self.s1, 'dataURI': f'mast:TESS/product/{self.s1}',
            'obs_collection': 'TESS', 'obs_id': self.s1.removesuffix('_lc.fits'),
        })

    def test_only_the_latest_version_of_a_qlp_sector_is_downloaded(self):
        names = [f'hlsp_qlp_tess_ffi_{end}' for end in (
            's0075-0000000123456789_tess_v02_llc', 's0075-0000000123456789_tess_v01_llc', 's0001-0000000123456789_tess_v01_llc',
        )]
        self.mast.query_criteria.return_value = Table({
            'obs_collection': ['HLSP'] * 3, 'obs_id': names, 'dataURL': [f'mast:HLSP/qlp/{name}.fits' for name in names],
        })
        self.mast.download_products.return_value = self.manifest()
        provenances.get_provenance('QLP').download(tess_id=123456789, progress=self.progress)
        self.assertEqual(self.downloaded(), [f'{names[2]}.fits', f'{names[0]}.fits'])

    def test_a_search_that_mast_fails_is_tried_again(self):
        # an overloaded MAST gives up on a search by itself, or does not answer in time:
        self.mast.query_criteria.side_effect = [RemoteServiceError('Request failed.'), requests.ReadTimeout('Read timed out.'), mock.DEFAULT]
        self.mast.download_products.return_value = self.manifest()
        with self.assertLogs('catalog.remote', 'WARNING'):
            self.assertEqual(len(self.download()), 2)
        self.assertEqual(self.progress.note.call_args_list, [
            mock.call('warning', 'MAST did not list the SPOC light curves (Request failed.); trying again.'),
            mock.call('warning', 'MAST did not list the SPOC light curves (Read timed out.); trying again.'),
        ])
        self.assertEqual(self.sleep.call_args_list, [mock.call(5)] * 2)

    def test_a_search_that_is_never_answered_stops_the_download(self):
        self.mast.query_criteria.side_effect = requests.ReadTimeout('Read timed out.')
        with self.assertLogs('catalog.remote', 'WARNING'), self.assertRaises(remote.MASTError) as raised:
            self.download()
        self.assertEqual(str(raised.exception), 'MAST did not list the SPOC light curves in 3 attempts; the last error was: Read timed out.')
        self.assertEqual(self.mast.query_criteria.call_count, 3)
        self.mast.download_products.assert_not_called()

    def test_a_file_that_times_out_is_tried_again(self):
        self.mast.download_products.side_effect = [
            requests.ReadTimeout('Read timed out.'), self.manifest('ERROR', 'HTTPError: 503'), self.manifest(), self.manifest(),
        ]
        with self.assertLogs('catalog.remote', 'WARNING'):
            self.assertEqual(len(self.download()), 2)
        self.assertEqual(self.downloaded(), [self.s1] * 3 + [self.s2])
        self.assertIn(mock.call.note('warning', f'MAST did not deliver {self.s1} (Read timed out.); trying again.'), self.progress.mock_calls)
        self.assertIn(mock.call.note('warning', f'MAST did not deliver {self.s1} (HTTPError: 503); trying again.'), self.progress.mock_calls)

    def test_a_file_that_never_arrives_stops_the_download(self):
        self.mast.download_products.side_effect = requests.ReadTimeout('Read timed out.')
        with self.assertLogs('catalog.remote', 'WARNING'), self.assertRaises(remote.MASTError) as raised:
            self.download()
        self.assertEqual(str(raised.exception), f'MAST did not deliver {self.s1} in 3 attempts; the last error was: Read timed out.')
        self.assertIsInstance(raised.exception, backend.SERVICE_ERRORS)
        self.assertEqual(self.downloaded(), [self.s1] * 3)
        self.assertEqual(self.sleep.call_args_list, [mock.call(5)] * 2)

    @override_settings(MAST_ATTEMPTS=1)
    def test_the_number_of_attempts_is_a_setting(self):
        self.mast.download_products.side_effect = requests.ReadTimeout('Read timed out.')
        with self.assertLogs('catalog.remote', 'WARNING'), self.assertRaises(remote.MASTError):
            self.download()
        self.assertEqual(self.downloaded(), [self.s1])
        self.sleep.assert_not_called()

    def test_nothing_to_download(self):
        self.mast.query_criteria.return_value = Table({'obs_collection': [], 'obs_id': [], 'dataURL': []})
        self.assertEqual(self.download(), [])
        self.mast.download_products.assert_not_called()

    def add_mast_data(self, *files):
        """A MAST_DATA directory with `files`, (provenance, name) each; returns their paths."""
        data_dir = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(override_settings(MAST_DATA=data_dir))
        paths = [f'{data_dir}/{provenance}/s{sector:04d}/{name}' for sector, (provenance, name) in enumerate(files, start=1)]
        for path in paths:
            os.makedirs(os.path.dirname(path))
            open(path, 'w').close()
        return paths

    def test_only_files_that_are_not_in_mast_data_are_downloaded(self):
        s1, *_ = self.add_mast_data(('SPOC', self.s1), ('QLP', self.s2))
        self.mast.download_products.return_value = self.manifest(path='downloaded')
        self.assertEqual(self.download(), [s1, 'downloaded'])
        self.assertEqual(self.downloaded(), [self.s2])

    def test_everything_is_downloaded_without_mast_data(self):
        # such as a network drive that is not mounted
        self.mast.download_products.return_value = self.manifest(path='downloaded')
        with override_settings(MAST_DATA='/nonexistent'):
            self.assertEqual(self.download(), ['downloaded'] * 2)

    def local_files(self, provenance, **ids):
        return provenances.get_provenance(provenance).local_files(SimpleNamespace(**ids))

    def test_local_files_are_found_by_the_tic(self):
        s2, s1, *_ = self.add_mast_data(('SPOC', self.s2), ('SPOC', self.s1), ('SPOC', self.s1.replace('123456789', '123456780')), ('QLP', self.s1))
        self.assertEqual(self.local_files('SPOC', tess_id=123456789), [s1, s2])
        self.assertEqual(self.local_files('SPOC', tess_id=1), [])
        self.mast.query_criteria.assert_not_called()

    def test_local_files_are_found_by_the_gaia_source(self):
        name = 'hlsp_tglc_tess_ffi_gaiaid-{}-s0001-cam1-ccd1_tess_v1_llc.fits'
        path, _ = self.add_mast_data(('TGLC', name.format(4660000000000000000)), ('TGLC', name.format(4660000000000000128)))
        self.assertEqual(self.local_files('TGLC', gaia_dr3_id=4660000000000000000), [path])
        self.assertEqual(self.local_files('TGLC', gaia_dr3_id=None), [])

    def test_only_the_latest_version_of_a_local_qlp_sector_is_used(self):
        _, new = self.add_mast_data(*(('QLP', f'hlsp_qlp_tess_ffi_s0075-0000000123456789_tess_v0{version}_llc.fits') for version in (1, 2)))
        self.assertEqual(self.local_files('QLP', tess_id=123456789), [new])


class VUFFIEBProvenanceTests(SimpleTestCase):
    """The local light curves of the FFI EBs (provenances.VUFFIEBProvenance)."""

    def setUp(self):
        self.data_dir = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(override_settings(VU_FFIEB_DATA=self.data_dir))
        self.provenance = provenances.get_provenance('VU_FFIEB')

    def add(self, tess_id, sector, start):
        """Adds the light curve of a TIC and sector to the data set, `start` being its first time; returns its path."""
        path = os.path.join(self.data_dir, f'{tess_id % 1000:03d}', f'hlsp_vu-ffieb_tess_ffi_s{sector:04d}-{tess_id:016d}_tess_v0.1_lc.fits')
        os.makedirs(os.path.dirname(path), exist_ok=True)
        fits.BinTableHDU.from_columns([
            fits.Column('TIME', 'D', array=start + np.arange(5.0)),
            fits.Column('FLUX', 'E', array=1 + start / 1000 + 0.001*np.arange(5)),
            fits.Column('FLUX_ERR', 'E', array=np.full(5, 0.01)),
        ]).writeto(path)
        return path

    def read(self, tess_id):
        return self.provenance.lc(tic=SimpleNamespace(tess_id=tess_id), files=self.provenance.download(tess_id=tess_id))

    def test_only_the_files_of_the_tic_are_found(self):
        paths = [self.add(1001, sector=60, start=300), self.add(1001, sector=4, start=200)]
        self.add(2001, sector=4, start=200)  # in the same subdirectory
        self.add(11001, sector=4, start=200)
        self.assertEqual(self.provenance.download(tess_id=1001), paths[::-1])
        self.assertEqual(self.provenance.files(SimpleNamespace(tess_id=1001)), paths[::-1])

    def test_all_sectors_are_read_in_time_order(self):
        for sector, start in ((4, 200), (1, 100), (60, 300)):
            self.add(1, sector=sector, start=start)
        times, fluxes, ferrs = self.read(1)
        np.testing.assert_array_equal(times, [*range(100, 105), *range(200, 205), *range(300, 305)])
        np.testing.assert_allclose(fluxes, np.repeat([1.1, 1.2, 1.3], 5) + np.tile(0.001*np.arange(5), 3), rtol=1e-6)  # as given, not normalized again
        np.testing.assert_allclose(ferrs, 0.01, rtol=1e-6)

    def test_a_tic_that_the_data_set_does_not_have(self):
        self.add(1, sector=4, start=200)
        self.assertEqual(self.provenance.download(tess_id=2), [])
        self.assertEqual([len(column) for column in self.read(2)], [0, 0, 0])

    def test_an_installation_without_the_data_set(self):
        # not in .env, a directory that is not there, and one that is empty (a drive that is not mounted):
        for data_dir in ('', os.path.join(self.data_dir, 'none'), self.data_dir):
            with self.subTest(data_dir=data_dir), override_settings(VU_FFIEB_DATA=data_dir):
                with self.assertRaisesMessage(ValueError, 'the VU_FFIEB light curves are not available here'):
                    self.provenance.download(tess_id=1)

    def test_a_metadata_refresh_keeps_the_provenance(self):
        # MAST never lists it, and update_meta() removes those that the site cannot read
        self.assertIn('VU_FFIEB', provenances.supported_provenances())


class SettingsTests(SimpleTestCase):
    """Settings read from the environment (tessEBs/settings.py)."""

    def env_ints(self, value, default=(5, 30)):
        with mock.patch.dict(os.environ, {'SOME_TIMEOUT': value}):
            return project_settings.env_ints('SOME_TIMEOUT', default)

    def test_numbers_are_read_from_the_environment(self):
        self.assertEqual(self.env_ints('10 60'), (10, 60))
        self.assertEqual(self.env_ints(' 7 ', default=(3,)), (7,))

    def test_an_unset_or_empty_variable_means_the_default(self):
        # docker compose passes variables that are not in .env as empty
        self.assertEqual(self.env_ints(''), (5, 30))
        with mock.patch.dict(os.environ, clear=True):
            self.assertEqual(project_settings.env_int('SOME_TIMEOUT', 3), 3)

    def test_a_bad_value_is_refused(self):
        for value in ('10', '10 60 90', '10 sixty', '10 0', '-5 30', '1.5 30'):
            with self.subTest(value=value), self.assertRaisesMessage(ImproperlyConfigured, 'SOME_TIMEOUT must be 2 positive whole numbers'):
                self.env_ints(value)
        with self.assertRaisesMessage(ImproperlyConfigured, 'SOME_TIMEOUT must be a positive whole number'):
            self.env_ints('0', default=(3,))

    def test_the_timeouts_of_mast_go_together(self):
        for connect, read in (settings.MAST_LOOKUP_TIMEOUT, settings.MAST_DOWNLOAD_TIMEOUT):
            # astroquery throws away an answer that took longer than MAST_QUERY_TIMEOUT:
            self.assertGreater(settings.MAST_QUERY_TIMEOUT, connect + read)
            # it may ask for the last time right before that, and the job does not report anything until the answer:
            self.assertGreater(settings.JOB_STALE_AFTER.total_seconds(), settings.MAST_QUERY_TIMEOUT + connect + read)


class JobTests(TestCase):
    """The TIC page's buttons as jobs (jobs.py), which run in the test's thread here."""

    @classmethod
    def setUpTestData(cls):
        cls.user = User.objects.create_user('curator')
        cls.tic = TIC.objects.create(tess_id=123456789, Tmag=10.0)
        cls.tic.provenances.add(Provenance.objects.create(name='SPOC'))

    def setUp(self):
        self.enterContext(mock.patch.object(jobs, '_run_in_background', lambda function, *args: function(*args)))
        self.client.force_login(self.user)

    def start(self, url_name, **data):
        response = self.client.post(reverse(url_name), {'tess_id': self.tic.tess_id, **data}, HTTP_ACCEPT='application/json')
        self.assertEqual(response.status_code, 202)
        self.assertEqual(list(get_messages(response.wsgi_request)), [])  # the dialog shows them instead
        return response.json()

    def poll(self, job):
        response = self.client.get(job['url'])
        self.assertEqual(response.status_code, 200)
        job = response.json()
        return {key: job[key] for key in ('kind', 'title', 'tess_id', 'state', 'steps', 'items_done', 'items_total', 'messages')}

    @mock.patch.object(TIC, 'attach_spds_to_data')
    @mock.patch.object(TIC, 'syndicate_data')
    def test_syndicate_job(self, syndicate_data, attach_spds_to_data):
        def syndicate(force_overwrite, progress):
            progress.step('Downloading the SPOC light curves', total=2)
            progress.advance(1)
            progress.note('warning', 'MAST did not deliver a_lc.fits (Read timed out.); trying again.')
            progress.advance(2)
        syndicate_data.side_effect = syndicate
        # the downloads' count, as the job recorded it before it went on to the periodograms:
        counts = []
        attach_spds_to_data.side_effect = lambda progress: counts.append(Job.objects.values_list('items_done', 'items_total').get())

        job = self.start('syndicate_data', force_overwrite='on')
        self.assertEqual(syndicate_data.call_args.kwargs['force_overwrite'], True)
        self.assertEqual(counts, [(2, 2)])
        self.assertEqual(Job.objects.get().username, 'curator')
        self.assertEqual(self.poll(job), {
            'kind': 'syndicate',
            'title': 'Syndicating the data of TIC 123456789',
            'tess_id': 123456789,
            'state': 'done',
            'steps': ['Downloading the SPOC light curves'],
            'items_done': 2,
            'items_total': 2,
            'messages': [
                ['warning', 'MAST did not deliver a_lc.fits (Read timed out.); trying again.'],
                ['success', 'TIC 123456789: data syndicated.'],
            ],
        })

    @mock.patch.object(TIC, 'syndicate_data', side_effect=remote.MASTError('MAST did not deliver a_lc.fits in 3 attempts'))
    def test_syndicate_job_when_mast_does_not_deliver(self, syndicate_data):
        job = self.poll(self.start('syndicate_data'))
        self.assertEqual(job['state'], 'failed')
        self.assertEqual(job['messages'], [['error', (
            'TIC 123456789: MAST did not deliver the light curves (MAST did not deliver a_lc.fits in 3 attempts). '
            'The files downloaded so far are kept, so syndicating again later continues where this stopped.'
        )]])

    @mock.patch.object(TIC, 'syndicate_data', side_effect=RuntimeError('out of disk space'))
    def test_unexpected_error(self, syndicate_data):
        with self.assertLogs('catalog.jobs', 'ERROR'):
            job = self.poll(self.start('syndicate_data'))
        self.assertEqual(job['state'], 'failed')
        self.assertEqual(job['messages'], [['error', (
            'TIC 123456789: the data syndication failed unexpectedly (out of disk space); the details are in the server log.'
        )]])

    @mock.patch('catalog.backend.download_meta', return_value=meta(Tmag=10.5))
    def test_meta_job(self, download_meta):
        eb = EB.objects.create(tic=self.tic, disposition=Disposition.CONFIRMED)
        job = self.poll(self.start('add_or_update_tic'))
        self.assertEqual(job['title'], 'Looking up the metadata of TIC 123456789')
        self.assertEqual((job['state'], job['steps']), ('done', ['Saving the metadata']))
        self.assertEqual(job['messages'], [['success', 'TIC 123456789: Tmag: 10.0 -> 10.5.']])
        self.assertIsInstance(download_meta.call_args.kwargs['progress'], jobs.JobProgress)

        # the changes are recorded in the EB's history as made by the curator who started the job:
        entry = eb.history.get()
        self.assertEqual((entry.username, entry.description), ('curator', 'metadata refreshed: Tmag: 10.0 -> 10.5'))

    @mock.patch('catalog.backend.download_meta', return_value=meta(Tmag=10.5))
    def test_meta_job_started_without_a_user_records_a_script(self, download_meta):
        eb = EB.objects.create(tic=self.tic, disposition=Disposition.CONFIRMED)
        jobs.start('meta', self.tic.tess_id, background=False)
        self.assertIsNone(eb.history.get().username)

    @mock.patch.object(TIC, 'syndicate_data')
    def test_a_running_job_is_joined(self, syndicate_data):
        running = Job.objects.create(kind='syndicate', tess_id=self.tic.tess_id)
        self.assertEqual(self.start('syndicate_data')['id'], str(running.pk))
        syndicate_data.assert_not_called()

    @mock.patch.object(TIC, 'attach_spds_to_data')
    @mock.patch.object(TIC, 'syndicate_data')
    def test_an_interrupted_job_is_started_again(self, syndicate_data, attach_spds_to_data):
        stale = Job.objects.create(kind='syndicate', tess_id=self.tic.tess_id, steps=['Downloading the SPOC light curves'])
        Job.objects.filter(pk=stale.pk).update(updated=timezone.now() - settings.JOB_STALE_AFTER - timedelta(seconds=1))
        job = self.poll({'url': reverse('job', kwargs={'job_id': stale.pk})})
        self.assertEqual(job['state'], 'interrupted')
        self.assertIn('most likely interrupted', job['messages'][0][1])

        self.assertNotEqual(self.start('syndicate_data')['id'], str(stale.pk))
        syndicate_data.assert_called_once()

    @mock.patch.object(TIC, 'attach_spds_to_data')
    @mock.patch.object(TIC, 'syndicate_data')
    def test_old_jobs_are_cleared(self, syndicate_data, attach_spds_to_data):
        old = Job.objects.create(kind='syndicate', tess_id=self.tic.tess_id, state='done')
        Job.objects.filter(pk=old.pk).update(updated=timezone.now() - settings.JOB_KEEP_FOR - timedelta(days=1))
        self.start('syndicate_data')
        self.assertFalse(Job.objects.filter(pk=old.pk).exists())
        self.assertEqual(Job.objects.count(), 1)

    def test_job_view_needs_a_login_and_a_job(self):
        job = Job.objects.create(kind='meta', tess_id=self.tic.tess_id)
        url = reverse('job', kwargs={'job_id': job.pk})
        self.client.logout()
        self.assertEqual(self.client.get(url).status_code, 302)

        self.client.force_login(self.user)
        self.assertEqual(self.client.get(reverse('job', kwargs={'job_id': '00000000-0000-0000-0000-000000000000'})).status_code, 404)

    def test_details_page_shows_the_dialog_and_running_jobs(self):
        job = Job.objects.create(kind='syndicate', tess_id=self.tic.tess_id, steps=['Downloading the SPOC light curves'])
        Job.objects.create(kind='meta', tess_id=self.tic.tess_id, state='done')
        stale = Job.objects.create(kind='meta', tess_id=self.tic.tess_id)
        Job.objects.filter(pk=stale.pk).update(updated=timezone.now() - settings.JOB_STALE_AFTER - timedelta(seconds=1))
        response = self.client.get(reverse('details', kwargs={'tess_id': self.tic.tess_id}))
        self.assertContains(response, 'data-job-title="Syndicating the data of TIC 123456789"')
        self.assertContains(response, 'data-loading="Opening the ephemerides of TIC 123456789"')
        self.assertContains(response, '<dialog id="job-dialog"')
        self.assertEqual([j['id'] for j in response.context['running_jobs']], [str(job.pk)])
        self.assertContains(response, f'"id": "{job.pk}"')

        # visitors have no buttons, so no dialog either:
        self.client.logout()
        response = self.client.get(reverse('details', kwargs={'tess_id': self.tic.tess_id}))
        self.assertNotContains(response, '<dialog id="job-dialog"')
        self.assertEqual(response.context['running_jobs'], [])


class LoginTests(TestCase):
    """Failed logins are limited by the address they come from, for two hours."""

    @classmethod
    def setUpTestData(cls):
        cls.user = User.objects.create_user('curator', password='right', is_staff=True)

    def login(self, password, address='198.51.100.7', url='login', forwarded='(null), {}'):
        """Logs in as the reverse proxy forwards it; returns the response."""
        self.client.logout()
        data = {'username': 'curator', 'password': password}
        return self.client.post(reverse(url), data, REMOTE_ADDR='172.18.0.1', HTTP_X_FORWARDED_FOR=forwarded.format(address))

    def assert_logged_in(self, response, logged_in=True):
        self.assertEqual(response.status_code == 302 and '_auth_user_id' in self.client.session, logged_in)

    def test_logins_are_refused_after_five_failures(self):
        for _ in range(4):
            self.assertContains(self.login('wrong'), "Your username and password didn't match.")
        for password in ('wrong', 'right'):
            with self.subTest(password=password):
                response = self.login(password)
                self.assertContains(response, 'There were 5 failed attempts to log in from your address', status_code=429)
                self.assertContains(response, 'disabled for 2 hours', status_code=429)
                self.assert_logged_in(response, False)
        self.assert_logged_in(self.login('right', url='admin:login'), False)
        self.assert_logged_in(self.login('right', address='198.51.100.8'))  # others can still log in

        # two hours after the last attempt, it is over:
        AccessAttempt.objects.update(attempt_time=timezone.now() - timedelta(hours=2, seconds=1))
        self.assert_logged_in(self.login('right'))

    def test_a_login_clears_the_failures(self):
        for _ in range(2):
            for _ in range(4):
                self.login('wrong')
            self.assert_logged_in(self.login('right'))

    def test_a_made_up_address_does_not_help(self):
        for number in range(4):
            self.login('wrong', forwarded=f'192.0.2.{number}, {{}}')
        self.assertEqual(self.login('wrong', forwarded='192.0.2.9, {}').status_code, 429)

    def test_failures_are_stored_without_the_password(self):
        self.login('a mistyped secret')
        attempt = AccessAttempt.objects.get()
        self.assertEqual(attempt.ip_address, '198.51.100.7')
        self.assertNotIn('secret', attempt.post_data)

    def test_client_address(self):
        for forwarded, address in (
            ('(null), 198.51.100.7', '198.51.100.7'), ('192.0.2.1, 2001:db8::7', '2001:db8::7'), ('198.51.100.7', '198.51.100.7'),
            ('', '127.0.0.1'), ('(null)', '127.0.0.1'), ('192.0.2.1, nonsense', '127.0.0.1'),
        ):
            with self.subTest(forwarded=forwarded):
                self.assertEqual(client_address(RequestFactory().get('/', HTTP_X_FORWARDED_FOR=forwarded)), address)
        self.assertEqual(client_address(RequestFactory().get('/')), '127.0.0.1')

    def test_lost_passwords_go_to_the_administrator(self):
        response = self.client.get(reverse('login'))
        self.assertContains(response, 'Lost your password? Please contact the administrator.')
        self.client.force_login(self.user)
        for page in (response, self.client.get(reverse('profile'))):
            self.assertNotRegex(page.content.decode(), 'password_reset|reset-password')

    def test_banner_buttons_work_from_every_page(self):
        for logged_in in (False, True):
            if logged_in:
                self.client.force_login(self.user)
            html = self.client.get(reverse('login')).content.decode()  # not at the top level, so relative links break
            addresses = re.findall(r"""<button onclick="location.href='([^']*)'">""", html)
            self.assertIn('/search', addresses)
            for address in addresses:
                with self.subTest(address=address, logged_in=logged_in):
                    self.assertTrue(address.startswith('/'))
                    self.assertEqual(self.client.get(address, follow=True).status_code, 200)

    def test_cookies_are_for_https_only(self):
        def flags(debug):
            """The two settings, as read in debug mode or not."""
            code = 'from tessEBs import settings as s; print(s.SESSION_COOKIE_SECURE, s.CSRF_COOKIE_SECURE)'
            env = {**os.environ, 'DJANGO_DEBUG': debug}
            return subprocess.run([sys.executable, '-c', code], env=env, cwd=settings.BASE_DIR, capture_output=True, text=True, check=True).stdout.split()

        self.assertEqual((flags('0'), flags('1')), (['True', 'True'], ['False', 'False']))


class NewsTests(TestCase):
    """The news page lists the published entries, newest first; the first ones come from a data migration."""

    seed_migration = importlib.import_module('catalog.migrations.0056_seed_news')

    def setUp(self):
        News.objects.all().delete()  # the seeded entries, if the test database was migrated

    def news_page(self):
        response = self.client.get(reverse('news'))
        self.assertEqual(response.status_code, 200)
        return response

    def test_news_page_lists_published_entries_newest_first(self):
        older = News.objects.create(date=date(2026, 12, 1), text='older')
        first = News.objects.create(date=date(2026, 12, 2), text='first of the day')
        second = News.objects.create(date=date(2026, 12, 2), text='second of the day')
        News.objects.create(date=date(2026, 12, 3), text='a draft', published=False)
        response = self.news_page()
        self.assertEqual(list(response.context['news']), [second, first, older])
        self.assertNotContains(response, 'a draft')
        self.assertContains(response, '2026-12-02')

    def test_news_page_without_entries(self):
        self.assertContains(self.news_page(), 'No news yet.')

    def test_news_text_is_escaped_and_links_web_addresses(self):
        News.objects.create(text='See https://example.org/page.\n<b>Second</b> line')
        response = self.news_page()
        self.assertContains(response, '<a href="https://example.org/page"')
        self.assertContains(response, '<br>&lt;b&gt;Second&lt;/b&gt; line')

    def test_a_new_entry_is_dated_today_and_published(self):
        entry = News.objects.create(text='today')
        self.assertEqual(entry.date, timezone.localdate())
        self.assertTrue(entry.published)

    def test_every_page_links_to_the_news(self):
        self.assertContains(self.news_page(), "location.href='/news'")

    def test_seeded_entries_are_oldest_first_and_can_be_removed(self):
        # oldest first, so that entries of the same day are shown newest first:
        days = [day for day, text in self.seed_migration.NEWS]
        self.assertEqual(days, sorted(days))
        self.seed_migration.seed(apps, None)
        shown = list(self.news_page().context['news'])
        self.assertEqual([(entry.date, entry.text) for entry in shown], self.seed_migration.NEWS[::-1])
        News.objects.create(text='posted later')
        self.seed_migration.unseed(apps, None)
        self.assertEqual(list(News.objects.values_list('text', flat=True)), ['posted later'])
