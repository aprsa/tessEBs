from django.contrib import admin
from django.contrib.auth.models import User
from django.forms.models import model_to_dict
from django.test import RequestFactory, TestCase
from django.urls import reverse

from .models import EB, TIC, Ephemeris, EphemerisSource, HistoryEntry, Origin, Sector


class EBHistoryTests(TestCase):
    @classmethod
    def setUpTestData(cls):
        cls.user = User.objects.create_user('curator', password='x', is_staff=True, is_superuser=True)
        cls.tic = TIC.objects.create(tess_id=123456789)
        cls.origin = Origin.objects.create(name='test')
        source = EphemerisSource.objects.create(model='manual', author='A. Curator')
        cls.eph1 = Ephemeris.objects.create(tic=cls.tic, source=source, bjd0=1000.0, period=1.5)
        cls.eph2 = Ephemeris.objects.create(tic=cls.tic, source=source, bjd0=1000.1, period=3.0)
        cls.eb = EB(tic=cls.tic, in_catalog=True, ephemeris=cls.eph1)
        cls.eb.save()
        cls.eb.origin.add(cls.origin)
        cls.eb2 = EB(tic=cls.tic, signal_id=2, in_catalog=False)
        cls.eb2.save()
        cls.other_eb = EB(tic=TIC.objects.create(tess_id=987654321), in_catalog=True)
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

    def test_triage_ephemeris_change_is_recorded(self):
        self.client.force_login(self.user)
        url = reverse('triage', kwargs={'tess_id': self.tic.tess_id})

        self.client.post(url, {'update_in_catalog': '', 'ephemeris': self.eph2.pk, 'eb': self.eb.pk})
        entry = self.eb.history.get()
        self.assertEqual(entry.username, 'curator')
        self.assertIn(f'{self.eph1} (A. Curator (manual)) -> {self.eph2}', entry.description)

        # applying the ephemeris that is already in the catalog is not a change:
        self.client.post(url, {'update_in_catalog': '', 'ephemeris': self.eph2.pk, 'eb': self.eb.pk})
        self.assertEqual(self.eb.history.count(), 1)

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
        sector = Sector.objects.create(
            sector_id=1, date_start='2018-07-25', date_end='2018-08-22',
            **{f'{p}_{c}': 0.0 for p in ('spacecraft', 'camera1', 'camera2', 'camera3', 'camera4') for c in ('ra', 'dec', 'roll')}
        )
        self._admin_edit(in_catalog='', source='FFI', sectors=[sector.pk])

        entry = self.eb.history.get()
        self.assertEqual(entry.username, 'curator')
        self.assertIn('in_catalog: True -> False', entry.description)
        self.assertIn('source: LCF -> FFI', entry.description)
        self.assertIn('sectors: none -> 1', entry.description)

    def test_admin_change_page_shows_history(self):
        self.eb.add_history('period doubled', username='curator')
        HistoryEntry.bulk_add('entry of another EB', [self.eb2])
        self.client.force_login(self.user)
        response = self.client.get(reverse('admin:catalog_eb_change', args=[self.eb.pk]))
        self.assertContains(response, 'period doubled')
        self.assertNotContains(response, 'entry of another EB')  # history is not offered as an editable field

    def test_admin_save_without_changes_is_not_recorded(self):
        self._admin_edit()
        self.assertFalse(self.eb.history.exists())

    def test_details_page_shows_history(self):
        self.eb.add_history('period doubled', username='curator')
        HistoryEntry.bulk_add('Gaia DR3 designation added', EB.objects.all())
        url = reverse('details', kwargs={'tess_id': self.tic.tess_id})

        response = self.client.get(url)
        self.assertContains(response, 'period doubled', count=1)
        # a shared entry is listed once, with only this TIC's signals:
        self.assertContains(response, 'Gaia DR3 designation added', count=1)
        self.assertContains(response, '<td> 1, 2 </td>', html=False)
        self.assertNotContains(response, 'curator')  # usernames are only shown to logged-in users

        self.client.force_login(self.user)
        self.assertContains(self.client.get(url), 'curator')
