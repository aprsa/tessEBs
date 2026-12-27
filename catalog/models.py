from django.conf import settings
from django.core.exceptions import ValidationError
from django.db import models, transaction
from django.utils import timezone
from . import backend
from .geometry import ECLIPSE_KEYS
from .pipeline import run_lombscargle
from .progress import Progress
from .provenances import supported_provenances

import logging
import os
import re
import uuid
import numpy as np
from astropy.io import fits
from astropy.table import Table
from typing import TYPE_CHECKING

logger = logging.getLogger(__name__)

if TYPE_CHECKING:
    # only in Pylance's bundled Django stubs; at runtime Django builds this manager class on the fly:
    from django.db.models.manager import ManyToManyRelatedManager


class Sector(models.Model):
    sector_id = models.IntegerField('sector id')
    date_start = models.DateField('start date')
    date_end = models.DateField('end date')
    spacecraft_ra = models.FloatField('spacecraft R.A.')
    spacecraft_dec = models.FloatField('spacecraft dec')
    spacecraft_roll = models.FloatField('spacecraft roll')
    camera1_ra = models.FloatField('camera 1 R.A.')
    camera1_dec = models.FloatField('camera 1 dec')
    camera1_roll = models.FloatField('camera 1 roll')
    camera2_ra = models.FloatField('camera 2 R.A.')
    camera2_dec = models.FloatField('camera 2 dec')
    camera2_roll = models.FloatField('camera 2 roll')
    camera3_ra = models.FloatField('camera 3 R.A.')
    camera3_dec = models.FloatField('camera 3 dec')
    camera3_roll = models.FloatField('camera 3 roll')
    camera4_ra = models.FloatField('camera 4 R.A.')
    camera4_dec = models.FloatField('camera 4 dec')
    camera4_roll = models.FloatField('camera 4 roll')

    @classmethod
    def time_ranges(cls, sector_ids):
        """
        The times that sectors start and end, as a list of (start, end) in
        BJD-2457000. They are midnights, as the table only has the dates.
        Raises a ValueError if a sector is not in the table.
        """
        def midnight(date):
            return date.toordinal() + 1721424.5 - 2457000

        sector_ids = set(sector_ids)
        dates = {s.sector_id: (midnight(s.date_start), midnight(s.date_end) + 1) for s in cls.objects.filter(sector_id__in=sector_ids)}
        missing = sector_ids - set(dates)
        if missing or not sector_ids:
            raise ValueError(f'{cls.describe(missing)} not in the sector table.' if missing else 'no sectors given.')
        return [dates[sector_id] for sector_id in sorted(sector_ids)]

    @staticmethod
    def describe(sector_ids, label=True):
        """Sectors in words, such as 'sectors 1-26, 40', or without the `label`, '1-26, 40'."""
        runs = []
        for sector_id in sorted(set(sector_ids)):
            if runs and sector_id == runs[-1][1] + 1:
                runs[-1][1] = sector_id
            else:
                runs.append([sector_id, sector_id])
        names = ', '.join(str(first) if first == last else f'{first}-{last}' for first, last in runs)
        if not label:
            return names
        return ('sector ' if len(set(sector_ids)) == 1 else 'sectors ') + names

    def __str__(self):
        return '%d' % self.sector_id

    def __repr__(self):
        return (
            f"<Sector(sector_id={self.sector_id}, "
            f"date_start={self.date_start}, "
            f"date_end={self.date_end}, "
            f"spacecraft_ra={self.spacecraft_ra}, "
            f"spacecraft_dec={self.spacecraft_dec}, "
            f"spacecraft_roll={self.spacecraft_roll}, "
            f"camera1_ra={self.camera1_ra}, "
            f"camera1_dec={self.camera1_dec}, "
            f"camera1_roll={self.camera1_roll}, "
            f"camera2_ra={self.camera2_ra}, "
            f"camera2_dec={self.camera2_dec}, "
            f"camera2_roll={self.camera2_roll}, "
            f"camera3_ra={self.camera3_ra}, "
            f"camera3_dec={self.camera3_dec}, "
            f"camera3_roll={self.camera3_roll}, "
            f"camera4_ra={self.camera4_ra}, "
            f"camera4_dec={self.camera4_dec}, "
            f"camera4_roll={self.camera4_roll})>"
        )


class Provenance(models.Model):
    name = models.CharField(max_length=32)

    def __str__(self):
        return f'{self.name}'

    def __repr__(self):
        return (
            f"<Provenance(name='{self.name}')>"
        )


class TIC(models.Model):
    # this class defines the fields from the TESS input catalog:
    tess_id = models.BigIntegerField('tess id', unique=True)
    ra = models.FloatField('ra', null=True, blank=True)
    dec = models.FloatField('dec', null=True, blank=True)
    glon = models.FloatField('galactic longitude', null=True, blank=True)
    glat = models.FloatField('galactic latitude', null=True, blank=True)
    Tmag = models.FloatField('tess magnitude', null=True, blank=True)
    teff = models.FloatField('effective temperature', null=True, blank=True)
    logg = models.FloatField('surface gravity', null=True, blank=True)
    abun = models.FloatField('metallicity', null=True, blank=True)
    pmra = models.FloatField('proper motion in ra [mas/yr]', null=True, blank=True)
    pmdec = models.FloatField('proper motion in dec [mas/yr]', null=True, blank=True)
    gaia_id = models.BigIntegerField('gaia id', null=True, blank=True)
    gaia_dr3_id = models.BigIntegerField('gaia dr3 id', null=True, blank=True)
    kepler_id = models.BigIntegerField('kepler id', null=True, blank=True)
    asas_id = models.CharField(max_length=20, null=True, blank=True)
    sectors = models.ManyToManyField(Sector, blank=True)
    provenances = models.ManyToManyField(Provenance, blank=True)

    # OBSOLETE:
    class DataType(models.TextChoices):
        FFI = 'FFI', 'Full Frame Image (FFI)'
        TPF = 'TPF', 'Target Pixel File (TPF)'
        LCF = 'LCF', 'Light Curve File (LCF)'
    datatype = models.CharField(max_length=3, choices=DataType.choices, default=DataType.LCF)

    class Meta:
        verbose_name_plural = 'TICs'

    @classmethod
    def update_meta(cls, tess_id, progress=None, username=None):
        """
        Looks up the metadata of a TIC at MAST, SIMBAD and the local TIC - Gaia
        crossmatch, and adds the TIC to the database or updates the stored one.

        A value that the lookup does not return (say, because SIMBAD is down)
        leaves the stored value alone. Sectors and provenances are only ever
        added, with two exceptions: sectors that the sector table does not have
        yet are left out, and so are provenances that the site cannot read (see
        provenances.supported_provenances); links to such provenances, made by
        older versions, are removed. Changes to an existing TIC are recorded in
        the history of its EBs.

        Parameters
        ----------
        tess_id : int, required
            TESS ID of the target star.
        progress : progress.Progress, optional
            Where to report each lookup as it starts.
        username : str, optional
            The curator who asked for the lookup, recorded with the changes in
            the history of the TIC's EBs; None (the default) for a script.

        Returns
        -------
        tuple
            (tic, changes, warnings): the TIC; what changed, as 'field: old -> new'
            (['added'] for a new TIC); and what could not be looked up or stored,
            as messages for the curator.

        Raises
        ------
        ValueError
            If the TIC is not found in the MAST database.
        backend.ServiceUnavailable
            If MAST does not answer.
        """

        progress = progress or Progress()
        meta = dict(backend.download_meta(tess_id, progress=progress))
        if meta.pop('status') != 'success':
            raise ValueError(f'TIC {tess_id} not found in the MAST database.')

        progress.step('Saving the metadata')
        sector_ids = set(meta.pop('sectors'))
        provenance_names = meta.pop('provenances')
        warnings = meta.pop('warnings')
        found = {name: value for name, value in meta.items() if value is not None}

        with transaction.atomic():
            tic, created = cls.objects.select_for_update().get_or_create(tess_id=tess_id, defaults=found)
            changes = ['added'] if created else []

            if not created:
                for name, value in found.items():
                    old = getattr(tic, name)
                    if old != value:
                        changes.append(f'{name}: {"none" if old is None else old} -> {value}')
                        setattr(tic, name, value)
                if changes:
                    tic.save()

            # add sectors that are new for this TIC, as long as the sector table has them:
            new_ids = sector_ids - set(tic.sectors.values_list('sector_id', flat=True))
            new_sectors = list(Sector.objects.filter(sector_id__in=new_ids).order_by('sector_id'))
            if new_sectors:
                tic.sectors.add(*new_sectors)
                if not created:
                    changes.append('sectors added: ' + ', '.join(str(s) for s in new_sectors))
            missing = sorted(new_ids - {s.sector_id for s in new_sectors})
            if missing:
                plural = len(missing) > 1
                warnings.append(
                    f'The sector table does not have sector{"s" if plural else ""} '
                    f'{", ".join(str(s) for s in missing)} yet, so this TIC was not linked to {"them" if plural else "it"}.'
                )

            # add provenances that are new for this TIC, as long as the site can read them:
            supported = supported_provenances()
            linked = set(tic.provenances.values_list('name', flat=True))
            new_provenances = [name for name in sorted(provenance_names) if name not in linked and name in supported]
            for name in new_provenances:
                provenance, _ = Provenance.objects.get_or_create(name=name)
                tic.provenances.add(provenance)
            if new_provenances and not created:
                changes.append('provenances added: ' + ', '.join(new_provenances))

            # older versions linked provenances the site cannot read, which breaks syndication:
            unreadable = sorted(linked - supported)
            if unreadable:
                tic.provenances.remove(*Provenance.objects.filter(name__in=unreadable))
                changes.append('provenances removed: ' + ', '.join(unreadable))

            unsupported = sorted(set(provenance_names) - supported)
            if unsupported:
                plural = len(unsupported) > 1
                warnings.append(
                    f'The site has no reader for the {", ".join(unsupported)} provenance{"s" if plural else ""} '
                    f'yet, so this TIC is not linked to {"them" if plural else "it"}.'
                )

            ebs = EB.objects.filter(tic=tic)
            if changes and ebs.exists():
                HistoryEntry.bulk_add('metadata refreshed: ' + '; '.join(changes), ebs, username=username)

        return tic, changes, warnings

    @classmethod
    def from_mast(cls, tess_id, **kwargs):
        """
        Pulls the TIC data from MAST and creates a new instance of the TIC class.
        If the TIC is already in the database, it will update the information
        from MAST (see `update_meta`).

        Parameters
        ----------
        tess_id : int, required
            TESS ID of the target star.
        syndicate_data : bool, optional, default True
            If True, the method will download the data from MAST.
        attach_spd_data : bool, optional, default True
            If True, the method will attach spectral power density data
            to the syndicated data. Note that `syndicate_data` must also
            be set to True.
        create_static : bool, optional, default False
            If True, the method will create static files for the target.
        static_dir : str, optional, default 'static/catalog'
            The directory where the static files will be stored.
        overwrite_static_files : bool, optional, default False
            If True, the method will overwrite existing static files.

        Returns
        -------
        TIC instance
            An instance of the TIC class with the data from MAST.

        Raises
        ------
        ValueError
            If the TIC is not found in the MAST database.
        backend.ServiceUnavailable
            If MAST does not answer.
        """

        tic, _, warnings = cls.update_meta(tess_id)
        for warning in warnings:
            logger.warning('TIC %s: %s', tess_id, warning)

        # download and syndicate data if requested:
        if kwargs.get('syndicate_data', True):
            force_overwrite = kwargs.get('overwrite_static_files', False)
            tic.syndicate_data(force_overwrite=force_overwrite)

            # attach SPD data if requested; light curves syndicated anew have none, so
            # theirs are computed anyway, while those of the light curves kept are reused:
            if kwargs.get('attach_spd_data', True):
                tic.attach_spds_to_data(force_overwrite=force_overwrite)

        # create static files if requested:
        if kwargs.get('create_static', False):
            force_overwrite = kwargs.get('overwrite_static_files', True)
            tic.create_static_files(force_overwrite=force_overwrite)

        return tic

    def syndicate_data(self, data_dir='static/catalog/lc_data', force_overwrite=False, progress=None, prefer_local=False):
        return backend.syndicate_data(self, dest_dir=data_dir, force_overwrite=force_overwrite, progress=progress, prefer_local=prefer_local)

    def attach_spds_to_data(self, data_dir='static/catalog/lc_data', force_overwrite=False, progress=None):
        # the method assumes that provenances are up to date.
        if self.provenances.count() == 0:
            raise ValueError(f'no provenances found for TIC {self.tess_id}')

        progress = progress or Progress()
        with fits.open(f'{data_dir}/tic{self.tess_id:010d}.fits', mode='update') as hdul:
            missing = []
            for provenance in [p.name for p in self.provenances.all()]:
                lc_hdu = hdul[provenance]
                if not isinstance(lc_hdu, fits.BinTableHDU):
                    raise TypeError(f'expected a FITS binary table for provenance {provenance}')

                # a light curve with no data from MAST has no periodogram:
                if lc_hdu.header['NAXIS2'] < 2:
                    if provenance+'-SPD' in hdul:
                        # this removes broken SPDs from old syndicated files:
                        hdul.pop(provenance+'-SPD')
                    continue

                if force_overwrite or provenance+'-SPD' not in hdul:
                    missing.append(provenance)

            if missing:
                progress.step('Computing the periodograms', total=len(missing))
            for done, provenance in enumerate(missing):
                progress.advance(done)
                spd = run_lombscargle(hdul[provenance].data)
                spd = np.vstack((spd['periods'], spd['powers'])).T

                # remove any old SPD data:
                if provenance+'-SPD' in hdul:
                    hdul.pop(provenance+'-SPD')

                hdul.append(fits.table_to_hdu(Table(spd, names=('periods', 'powers'), meta={'extname': provenance+'-SPD'})))
            progress.advance(len(missing))

    def get_lightcurve(self, provenance=None):
        """
        Get the syndicated lightcurve data for the TIC.

        Arguments:
        ---------
        provenance : str
            The provenance name to select the data from. If None, the
            provenance will default to the first one in the list.
        """
        return backend.load_data(self.tess_id, provenance=provenance)

    def get_spd(self, provenance=None):
        """
        Get the syndicated spectral power density data for the TIC.

        Arguments:
        ---------
        provenance : str
            The provenance name to select the data from. If None, the
            provenance will default to the first one in the list.
        """
        return backend.load_data(self.tess_id, datatype='spd', provenance=provenance)

    @classmethod
    def add_to_triage(cls, tess_id, ephemeris, source):
        """
        Ingest an entry into triage. Thus class method does the following steps:
        * looks up TIC instance from the passed `tess_id`; if not found, it adds it via MAST;
        * TODO: checks data availability against MAST and downloads any missing data;
        * takes proposed ephemerides as a list of quadruplets (bjd0, period, model, version).

        Parameters
        ----------
        * tess_id
        * ephemerides

        Raises
        ------
        ValueError
            _description_
        ValueError
            _description_
        """

        # look up tess_id and add it if not found:
        tics = cls.objects.filter(tess_id=tess_id)
        if len(tics) == 0:
            tic = cls.from_mast(tess_id)
            tic.save()
        else:
            tic = tics[0]

        # look up ephemeris source and add it if not found:
        if isinstance(source, dict):
            model = source.setdefault('model', '')
            version = source.setdefault('version', '')
            author = source.setdefault('author', '')
            reference = source.setdefault('reference', '')

            matches = EphemerisSource.objects.filter(model=model, version=version)
            if len(matches) == 0:
                source = EphemerisSource(model=model, version=version, author=author, reference=reference)
                source.save()
            elif len(matches) > 1:
                raise ValueError('source is not uniquely identified by the passed dictionary fields.')
            else:
                source = matches[0]
        elif isinstance(source, EphemerisSource):
            # we got passed the instance of EphemerisSource already, nothing to do.
            pass
        else:
            raise ValueError('source needs to be either an EphemerisSource instance or a dictionary.')

        # instantiate ephemeris if necessary:
        if isinstance(ephemeris, dict):
            bjd0 = ephemeris.setdefault('bjd0', 0.0)
            bjd0_uncert = ephemeris.setdefault('bjd0_uncert', 0.0)
            period = ephemeris.setdefault('period', 1.0)
            period_uncert = ephemeris.setdefault('period_uncert', 0.0)

            ephemeris = Ephemeris(tic=tic, source=source, bjd0=bjd0, bjd0_uncert=bjd0_uncert, period=period, period_uncert=period_uncert)
            ephemeris.save()
        elif isinstance(ephemeris, Ephemeris):
            ephemeris.tic = tic
            ephemeris.source = source
            ephemeris.save()
        else:
            raise ValueError('ephemeris needs to be either an Ephemeris instance or a dictionary')

        # add ephemeris to the TIC:
        # tic.ephemerides.add(ephemeris)

        # look up origin if given and add it if not found:
        # origin = kwargs.get('origin', None)
        # if origin is not None:
        #     origins = Origin.objects.filter(name=origin)
        #     if len(origins) == 0:
        #         origin = Origin(name=origin)
        #         origin.save()
        #     else:
        #         origin = origins[0]

        # prepare the TIC for triage:
        tic.prep_for_triage(ephemerides=[ephemeris])

        return tic

    def create_static_files(self, static_dir='static/catalog', provenance=None, plot_lc=True, plot_spd=True, force_overwrite=False):
        """
        Create static files for the TIC. Static files include:
        * lightcurve plots
        * spectral power density plots
        All are png files; see backend.plot_path() for where they go.

        Parameters
        ----------
        static_dir : str, optional, default 'static/catalog'
            The root directory where the static files will be stored.
        provenance : str, optional, default None
            The provenance name to select the data from. If None, all
            provenances will be used.
        plot_lc : bool, optional, default True
            If True, the method will generate lightcurve plots.
        plot_spd : bool, optional, default True
            If True, the method will generate spectral power density plots.
        force_overwrite : bool, optional, default False
            If True, the method will overwrite existing files.

        Raises
        ------
        ValueError
            If no fits data are found for the TIC.
        """

        provenances = [provenance] if provenance is not None else [p.name for p in self.provenances.all()]

        if plot_lc:
            for provenance in provenances:
                fname = f'{static_dir}/{backend.plot_path(self.tess_id, provenance, "lc")}'
                if os.path.exists(fname) and not force_overwrite:
                    continue

                data = self.get_lightcurve(provenance=provenance)
                if len(data[provenance]) <= 1:
                    continue

                fig, ax = backend.new_plot('Truncated Barycentric Julian Date', 'Normalized PDC flux', figsize=(16, 5))
                ax.plot(data[provenance]['times'], data[provenance]['fluxes'], 'b.')
                backend.save_plot(fig, fname)

                flt = data[provenance]['times'] < data[provenance]['times'][0] + 10  # first 10 days of data
                fig, ax = backend.new_plot('Truncated Barycentric Julian Date', 'Normalized PDC flux', figsize=(16, 5))
                ax.plot(data[provenance]['times'][flt], data[provenance]['fluxes'][flt], 'b.')
                backend.save_plot(fig, f'{static_dir}/{backend.plot_path(self.tess_id, provenance, "zlc")}')

        if plot_spd:
            for provenance in provenances:
                fname = f'{static_dir}/{backend.plot_path(self.tess_id, provenance, "spd")}'
                if os.path.exists(fname) and not force_overwrite:
                    continue

                try:
                    data = self.get_spd(provenance=provenance)
                except KeyError:  # no periodogram for this provenance
                    continue
                if np.all(np.isnan(data[provenance]['powers'])):
                    continue

                fig, ax = backend.new_plot('Period [d]', 'Lomb-Scargle power (log scale)')
                ax.set_yscale('log')
                ax.plot(data[provenance]['periods'], data[provenance]['powers'], 'b-')
                backend.save_plot(fig, fname)

    def prep_for_triage(self, static_dir='static/catalog', filelist=None, ephemerides=None):
        # under review.
        return
        # lcfn = f'{static_dir}/lc_data/tic{self.tess_id:010d}.norm.lc'
        # if os.path.exists(lcfn):
        #     times, fluxes = np.loadtxt(lcfn, usecols=(0, 1), unpack=True)
        # else:
        #     times, fluxes, _ = read_from_all_fits(self.tess_id, filelist=filelist)

        # if times is None or fluxes is None:
        #     raise ValueError(f'cannot find any local data associated with TIC {self.tess_id:010d}.')

        # if ephemerides is None:
        #     ephemerides = self.ephemerides.all()

        # for eph in ephemerides:
        #     for period_str, period_mult, in zip(['half', 'period', 'double'], [0.5, 1.0, 2.0]):
        #         phases = bjd2phase(times=times, bjd0=eph.bjd0 if eph.bjd0 is not None else 0.0, period=eph.period*period_mult)

        #         plt.figure()
        #         plt.xlabel('Phase')
        #         plt.ylabel('Normalized PDC flux')
        #         plt.title(f'TIC {self.tess_id:010d}, period {eph.period*period_mult:0.8f} days')
        #         plt.plot(phases, fluxes, 'b.')
        #         plt.plot(phases[phases > +0.4]-1.0, fluxes[phases > +0.4], 'c.')
        #         plt.plot(phases[phases < -0.4]+1.0, fluxes[phases < -0.4], 'c.')
        #         plt.savefig(f'{static_dir}/triage/tic{self.tess_id:010d}.{eph.pk}.{period_str}.phase.png')
        #         plt.close()

    def describe_sectors(self):
        """The sectors the TIC was observed in, such as '14-26, 40-41', for the pages."""
        return Sector.describe([sector.sector_id for sector in self.sectors.all()], label=False)

    def __str__(self):
        return '%10d' % self.tess_id

    def __repr__(self):
        return (
            f"<TIC(tess_id={self.tess_id}, "
            f"ra={self.ra}, "
            f"dec={self.dec}, "
            f"glon={self.glon}, "
            f"glat={self.glat}, "
            f"Tmag={self.Tmag}, "
            f"teff={self.teff}, "
            f"logg={self.logg}, "
            f"abun={self.abun}, "
            f"pmra={self.pmra}, "
            f"pmdec={self.pmdec}, "
            f"gaia_id={self.gaia_id}, "
            f"gaia_dr3_id={self.gaia_dr3_id}, "
            f"kepler_id={self.kepler_id}, "
            f"asas_id={self.asas_id}, "
            f"sectors={self.sectors.all()}, "
            f"provenances={self.provenances.all()}, "
            f"datatype={self.datatype})>"
        )


class BLS_run(models.Model):
    # inputs:
    tic = models.ForeignKey('catalog.TIC', on_delete=models.PROTECT)
    duration = models.FloatField('duration', null=False, blank=False)
    min_eclipses = models.IntegerField('minimum number of eclipses', null=False, blank=False)
    pmin = models.FloatField('minimum period', null=False, blank=False)
    pmax = models.FloatField('maximum period', null=False, blank=False)

    # main deliverables:
    bjd0 = models.FloatField('time of first eclipse', null=False, blank=False)
    period = models.FloatField('period', null=False, blank=False)
    max_power = models.FloatField('maximum SPD power', null=False, blank=False)
    bls_logp = models.FloatField('log-likelihood for the first eclipse', null=False, blank=False)

    # diagnostics:
    date_run = models.DateTimeField('BLS run date', auto_now_add=True)
    depth = models.FloatField('eclipse depth', null=False, blank=False)
    depth_unc = models.FloatField('eclipse depth uncertainty', null=False, blank=False)
    depth_odd = models.FloatField('double-period odd eclipse depth', null=False, blank=False)
    depth_odd_unc = models.FloatField('double-period odd eclipse depth uncertainty', null=False, blank=False)
    depth_even = models.FloatField('double-period even eclipse depth', null=False, blank=False)
    depth_even_unc = models.FloatField('double-period even eclipse depth uncertainty', null=False, blank=False)
    depth_half = models.FloatField('half-period eclipse depth', null=False, blank=False)
    depth_half_unc = models.FloatField('half-period eclipse depth uncertainty', null=False, blank=False)

    def __str__(self):
        return f'TIC {self.tic.tess_id} t0={self.bjd0:6.6f} P0={self.period:6.6f}'

    def __repr__(self):
        return (
            f"<BLS_run(tic={self.tic}, "
            f"duration={self.duration}, "
            f"min_eclipses={self.min_eclipses}, "
            f"pmin={self.pmin}, "
            f"pmax={self.pmax}, "
            f"bjd0={self.bjd0}, "
            f"period={self.period}, "
            f"max_power={self.max_power}, "
            f"bls_logp={self.bls_logp}, "
            f"date_run={self.date_run}, "
            f"depth={self.depth}, "
            f"depth_unc={self.depth_unc}, "
            f"depth_odd={self.depth_odd}, "
            f"depth_odd_unc={self.depth_odd_unc}, "
            f"depth_even={self.depth_even}, "
            f"depth_even_unc={self.depth_even_unc}, "
            f"depth_half={self.depth_half}, "
            f"depth_half_unc={self.depth_half_unc})>"
        )


class Origin(models.Model):
    name = models.CharField(max_length=32)

    def __str__(self):
        return self.name

    def __repr__(self):
        return (
            f"<Origin(name='{self.name}')>"
        )


class HistoryEntry(models.Model):
    """
    A history entry, shared by all EBs it applies to (for example, a bulk
    update from an external table); create it with HistoryEntry.bulk_add() or
    EB.add_history().
    """

    timestamp = models.DateTimeField('timestamp', auto_now_add=True)
    username = models.CharField('username', max_length=150, null=True, blank=True)  # None for changes made by scripts
    description = models.TextField('description')

    # the reverse side of EB.history, which Django adds at runtime; it is
    # declared here (as an annotation only) so that type checkers know it:
    eb_history: 'ManyToManyRelatedManager[EB, models.Model]'

    class Meta:
        ordering = ['timestamp', 'pk']
        verbose_name_plural = 'history entries'

    @classmethod
    def bulk_add(cls, description, ebs, username=None):
        """
        Record a single history entry that applies to all passed EBs.

        Parameters
        ----------
        description : str
            What changed; include the old and new values where it makes sense,
            so the entry stays meaningful after the objects it mentions are gone.
        ebs : iterable of EB or EB queryset
            The EBs the change applies to.
        username : str, optional
            Who made the change; leave as None for scripted changes.

        Returns
        -------
        HistoryEntry
            The new history entry.

        Raises
        ------
        ValueError
            If `ebs` is empty.
        """
        ebs = list(ebs)
        if not ebs:
            raise ValueError('a history entry needs at least one EB to apply to.')

        with transaction.atomic():
            entry = cls.objects.create(description=description, username=username)
            entry.eb_history.add(*ebs)
        return entry

    def __str__(self):
        return f'{self.timestamp}: {self.description}'

    def __repr__(self):
        return (
            f"<HistoryEntry(timestamp={self.timestamp}, "
            f"username='{self.username}', "
            f"description='{self.description}')>"
        )


class Disposition(models.TextChoices):
    """What an EB is considered to be; the catalog consists of the confirmed ones."""

    CANDIDATE = 'candidate', 'candidate'  # proposed as an EB, and not vetted yet
    STAGED = 'staged', 'staged'  # waits to be released, for example until the paper on it is out
    CONFIRMED = 'confirmed', 'confirmed'  # vetted, and in the catalog
    FALSE_POSITIVE = 'false_positive', 'false positive'  # vetted, and not an EB


class EBQuerySet(models.QuerySet):
    def with_related(self, *names):
        """
        The EBs with their TICs and ephemerides, for pages that list many of them:
        everything is read at once, instead of with separate queries for each EB. Of
        the lists that a TIC has, `names` are read: 'sectors' (in order), 'provenances'.
        """
        lists = {
            'sectors': models.Prefetch('tic__sectors', Sector.objects.only('sector_id').order_by('sector_id')),
            'provenances': 'tic__provenances',
        }
        return self.select_related('tic', 'ephemeris').prefetch_related(*(lists[name] for name in names))

    def shown(self):
        """
        The EBs that the pages show by default: those in the catalog, and those of
        TICs that have none in it. A signal outside the catalog is thus left out
        when its TIC has another one in the catalog.
        """
        confirmed = EB.objects.filter(tic=models.OuterRef('tic'), disposition=Disposition.CONFIRMED)
        return self.filter(models.Q(disposition=Disposition.CONFIRMED) | ~models.Exists(confirmed))

    def visible_to(self, user):
        """
        The EBs that `user` may see: all of them for users who are logged in, and
        those that are public (see EB.UNRELEASED) for everyone else. Every page that
        shows EBs outside the catalog has to start from this.
        """
        return self.all() if user.is_authenticated else self.exclude(EB.UNRELEASED)

    def withheld_from(self, user):
        """The EBs that `user` may not see; the others are visible_to() them."""
        return self.none() if user.is_authenticated else self.filter(EB.UNRELEASED)


class EB(models.Model):
    tic = models.ForeignKey('catalog.TIC', on_delete=models.PROTECT)
    origin = models.ManyToManyField(Origin)
    signal_id = models.IntegerField('signal id', default=1)

    # what the latest entry of the disposition log says; it is changed by adding an entry (see
    # DispositionEntry). The database has the default too, so that bulk inserts can leave it out:
    disposition = models.CharField('disposition', max_length=16, choices=Disposition.choices, default=Disposition.CANDIDATE, db_default=Disposition.CANDIDATE)
    release_date = models.DateField('tentative release date', null=True, blank=True, help_text='When a staged EB is expected to become public; its page says so. A false positive with a date is withheld from visitors too.')

    # the EBs that only users who are logged in may see. A staged EB that turns out to be a false
    # positive keeps its release date, because its data are as unpublished as they were:
    UNRELEASED = models.Q(disposition=Disposition.STAGED) | models.Q(disposition=Disposition.FALSE_POSITIVE, release_date__isnull=False)

    date_added = models.DateTimeField('date added', auto_now_add=True)
    date_modified = models.DateTimeField('date modified', null=True, blank=True, auto_now=True)
    history = models.ManyToManyField(HistoryEntry, blank=True, related_name='eb_history')

    # define data source choices:
    class ObjectSource(models.TextChoices):
        FFI = 'FFI', 'Full Frame Image (FFI)'
        TPF = 'TPF', 'Target Pixel File (TPF)'
        LCF = 'LCF', 'Light Curve File (LCF)'
    source = models.CharField(max_length=3, choices=ObjectSource.choices, default=ObjectSource.LCF)

    # several EBs can share an ephemeris: the same signal in blended sources, or
    # recorded from more than one data source:
    ephemeris = models.ForeignKey('catalog.Ephemeris', on_delete=models.SET_NULL, null=True, blank=True, related_name='ebs')
    morph_coeff = models.FloatField('morphology coefficient', null=True, blank=True)
    p_blend = models.FloatField('blend probability', null=True, blank=True)

    # eclipse properties:
    # TODO: create a new class for eclipse properties!
    prim_width_pf = models.FloatField('primary eclipse width from the polyfit model', null=True, blank=True, editable=False)
    sec_width_pf = models.FloatField('secondary eclipse width from the polyfit model', null=True, blank=True, editable=False)
    prim_depth_pf = models.FloatField('primary eclipse depth from the polyfit model', null=True, blank=True, editable=False)
    sec_depth_pf = models.FloatField('secondary eclipse depth from the polyfit model', null=True, blank=True, editable=False)
    prim_pos_pf = models.FloatField('primary eclipse position from the polyfit model', null=True, blank=True, editable=False)
    sec_pos_pf = models.FloatField('secondary eclipse position from the polyfit model', null=True, blank=True, editable=False)

    prim_width_2g = models.FloatField('primary eclipse width from the 2-gaussian model', null=True, blank=True, editable=False)
    sec_width_2g = models.FloatField('secondary eclipse width from the 2-gaussian model', null=True, blank=True, editable=False)
    prim_depth_2g = models.FloatField('primary eclipse depth from the 2-gaussian model', null=True, blank=True, editable=False)
    sec_depth_2g = models.FloatField('secondary eclipse depth from the 2-gaussian model', null=True, blank=True, editable=False)
    prim_pos_2g = models.FloatField('primary eclipse position from the 2-gaussian model', null=True, blank=True, editable=False)
    sec_pos_2g = models.FloatField('secondary eclipse position from the 2-gaussian model', null=True, blank=True, editable=False)

    # flags:
    ambiguous = models.BooleanField('ambiguous', default=False)
    insufficient = models.BooleanField('insufficient cycles', default=False)
    heartbeat = models.BooleanField('heartbeat star', default=False)
    pulscomp = models.BooleanField('pulsating component', default=False)
    multi = models.BooleanField('multiperiodic system', default=False)

    objects = EBQuerySet.as_manager()

    class Meta:
        constraints = [
            models.UniqueConstraint(fields=['tic', 'signal_id'], name='eb_id'),
        ]
        indexes = [
            models.Index(fields=['disposition'], name='eb_disposition'),
        ]
        verbose_name_plural = 'EBs'

    def save(self, *args, **kwargs):
        """
        Save the EB. Passing any of the ingest keyword arguments (`origin`,
        `sectors`, `tol`, `force_adding`) when saving a new EB checks it
        against the EBs already recorded for its TIC:

        * the first EB of a TIC is saved as signal 1;
        * an EB without a period is refused if the TIC already has EBs;
        * an EB whose period is within `tol` of an existing EB's period is
          refused;
        * otherwise, if the TIC has an EB without a period, that EB is taken
          to be this signal: its ephemeris is filled in, `origin` is added to
          it, and this instance is reloaded as that EB. The other fields of the
          existing EB are kept;
        * otherwise the EB is saved as a new signal, numbered after the
          highest existing signal id.

        Pass `force_adding=True` to skip these checks and always save a new
        signal. Without ingest keyword arguments, or for an EB that is
        already saved, this is the regular Django save().

        Parameters
        ----------
        origin : Origin, optional
            Origin to add to the EB.
        sectors : iterable of Sector, optional
            Sectors to add to the EB's TIC, which holds the sectors of all of
            its EBs; none are added if the EB is refused.
        tol : float, optional
            Tolerance, in days, for two periods to be the same signal;
            default 1e-3.
        force_adding : bool, optional
            Save as a new signal even if the checks above would refuse it;
            default False.
        """

        RECOGNIZED_KWARGS = [
            'origin',        # add an origin to the EB (Origin instance)
            'sectors',       # add sectors to the EB's TIC (Sector instances)
            'tol',
            'force_adding'
        ]

        ingest = {name: kwargs.pop(name) for name in RECOGNIZED_KWARGS if name in kwargs}

        origin = ingest.get('origin', None)
        sectors = ingest.get('sectors', [])

        existing_eb = self.pk is not None
        force_add = ingest.get('force_adding', False)

        # plain saves and updates of saved EBs skip the ingest checks:
        if not ingest or existing_eb:
            super().save(*args, **kwargs)
            if ingest:
                self.tic.sectors.add(*sectors)
                if origin is not None:
                    self.origin.add(origin)
            return

        # all EBs associated with the parent TIC and their ephemerides:
        siblings = list(EB.objects.filter(tic=self.tic).select_related('ephemeris').order_by('signal_id'))

        # the first EB of a TIC is saved irrespective of whether the period is known:
        if not siblings:
            super().save(*args, **kwargs)
            self.tic.sectors.add(*sectors)
            if origin is not None:
                self.origin.add(origin)
            return

        if not force_add:
            period = self.ephemeris.period if self.ephemeris is not None else None
            if period is None:
                print(f'TIC {self.tic.tess_id:010d} is already present in the database, not saving (pass force_adding=True to override).')
                return

            tol = ingest.get('tol', 1e-3)
            for entry in siblings:
                entry_period = entry.ephemeris.period if entry.ephemeris is not None else None
                if entry_period is not None and abs(period-entry_period) < tol:
                    print(f'TIC {self.tic.tess_id:010d} with period {period:5.5f}-d already exists (signal {entry.signal_id:02d}), not saving (pass force_adding=True to override).')
                    return

            # an existing EB without a period is this signal, recorded before its period was known:
            for entry in siblings:
                if entry.ephemeris is None or entry.ephemeris.period is None:
                    with transaction.atomic():
                        old_ephem = entry.ephemeris
                        entry.ephemeris = self.ephemeris
                        entry.save()
                        self.tic.sectors.add(*sectors)
                        if origin is not None:
                            entry.origin.add(origin)
                        old = f'{old_ephem} ({old_ephem.source})' if old_ephem else 'none'
                        entry.add_history(f'ephemeris filled in on ingest: {old} -> {self.ephemeris} ({self.ephemeris.source})')

                    # leave the caller holding the saved EB:
                    self.pk = entry.pk
                    self.refresh_from_db()
                    return

        # a new signal; numbered after the highest signal id, as signals may have been deleted:
        self.signal_id = max(entry.signal_id for entry in siblings) + 1
        super().save(*args, **kwargs)
        self.tic.sectors.add(*sectors)
        if origin is not None:
            self.origin.add(origin)

    @property
    def in_catalog(self):
        """Whether the EB is in the catalog, which is what its disposition says."""
        return self.disposition == Disposition.CONFIRMED

    def add_history(self, description, username=None):
        """
        Record a change to this EB in its history. For a change that applies
        to many EBs, use HistoryEntry.bulk_add() to share a single entry.

        Parameters
        ----------
        description : str
            What changed; include the old and new values where it makes sense,
            so the entry stays meaningful after the objects it mentions are gone.
        username : str, optional
            Who made the change; leave as None for scripted changes.

        Returns
        -------
        HistoryEntry
            The new history entry.
        """
        return HistoryEntry.bulk_add(description, [self], username=username)

    def fit_geometry(self, provenance=None, sectors=None, force_overwrite=False, username=None):
        """
        Fit the polyfit and two-Gaussian models to the syndicated light curve,
        and save the widths, depths and phases of the eclipses.

        Parameters
        ----------
        provenance : str, optional
            The provenance of the light curve; by default the one that the
            pages of the TIC open with, or the next one if that has no data
            from the `sectors`.
        sectors : iterable of int, optional
            The sectors to use, for example range(1, 27) if the period is not
            precise enough to line up the eclipses of later ones; by default
            all of them. They are told apart by their dates, so up to a day of
            an adjacent sector can be included.
        force_overwrite : bool, optional
            If True, the values of both models are replaced; by default, a
            model that the EB already has values of is left as it is.
        username : str, optional
            Who asked for it, for the history; leave as None for a script.

        Returns
        -------
        list of str
            The models that were fitted, 'polyfit' and '2gaussian'.

        Raises
        ------
        FileNotFoundError, ValueError
            If there is no light curve or ephemeris to do it with (see
            backend.fit_geometry()), or if a sector is not in the sector table.
        """

        GEOMETRY_MODELS = {
            'polyfit': tuple(f'{key}_pf' for key in ECLIPSE_KEYS),
            '2gaussian': tuple(f'{key}_2g' for key in ECLIPSE_KEYS),
        }


        def filled(model):
            return any(getattr(self, field) is not None for field in GEOMETRY_MODELS[model])

        models = [model for model in GEOMETRY_MODELS if force_overwrite or not filled(model)]
        if not models:
            return []

        sectors = None if sectors is None else list(sectors)
        time_ranges = None if sectors is None else Sector.time_ranges(sectors)
        values, provenance = backend.fit_geometry(self.tic.tess_id, self.ephemeris, provenance=provenance, time_ranges=time_ranges)
        fields = [field for model in models for field in GEOMETRY_MODELS[model]]
        used = 'all available sectors' if sectors is None else Sector.describe(sectors)
        description = f'geometric parameters for {" and ".join(models)} updated from {provenance} in {used}.'
        for field in fields:
            setattr(self, field, values[field])
        with transaction.atomic():
            self.save(update_fields=[*fields, 'date_modified'])
            self.add_history(description, username=username)
        return models

    def create_static_files(self, static_dir='static/catalog', provenance=None, plot_ph=True, force_overwrite=False):
        provenances = [provenance] if provenance is not None else [p.name for p in self.tic.provenances.all()]

        if plot_ph:
            eph = self.ephemeris
            bjd0 = eph.bjd0 if eph and eph.bjd0 is not None else 0.0
            period = eph.period if eph and eph.period is not None else 1.0

            for provenance in provenances:
                fname = f'{static_dir}/{backend.plot_path(self.tic.tess_id, provenance, "ph", self.signal_id)}'
                if os.path.exists(fname) and not force_overwrite:
                    continue

                try:
                    data = self.tic.get_lightcurve(provenance=provenance)
                except (ValueError, FileNotFoundError):  # local FITS file or requested provenance is missing
                    continue
                if len(data[provenance]) <= 1:
                    continue

                phases = backend.bjd2phase(times=data[provenance]['times'], bjd0=bjd0, period=period)

                fig, ax = backend.new_plot('Phase', 'Normalized PDC flux', title=f'TIC {self.tic.tess_id:010d}, period {period:0.4f} days')
                ax.plot(phases, data[provenance]['fluxes'], 'b.')
                ax.plot(phases[phases > +0.4]-1.0, data[provenance]['fluxes'][phases > +0.4], 'b.')
                ax.plot(phases[phases < -0.4]+1.0, data[provenance]['fluxes'][phases < -0.4], 'b.')
                backend.save_plot(fig, fname)

    def __str__(self):
        return '%010d:%02d' % (self.tic.tess_id, self.signal_id)

    def __repr__(self):
        return (
            f"<EB(tic={self.tic}, "
            f"signal_id={self.signal_id}, "
            f"disposition='{self.disposition}', "
            f"date_added={self.date_added}, "
            f"date_modified={self.date_modified}, "
            f"source='{self.source}', "
            f"ephemeris={self.ephemeris}, "
            f"morph_coeff={self.morph_coeff}, "
            f"prim_width_pf={self.prim_width_pf}, "
            f"sec_width_pf={self.sec_width_pf}, "
            f"prim_depth_pf={self.prim_depth_pf}, "
            f"sec_depth_pf={self.sec_depth_pf}, "
            f"prim_pos_pf={self.prim_pos_pf}, "
            f"sec_pos_pf={self.sec_pos_pf}, "
            f"prim_width_2g={self.prim_width_2g}, "
            f"sec_width_2g={self.sec_width_2g}, "
            f"prim_depth_2g={self.prim_depth_2g}, "
            f"sec_depth_2g={self.sec_depth_2g}, "f""
            f"prim_pos_2g={self.prim_pos_2g}, "
            f"sec_pos_2g={self.sec_pos_2g}, "
            f"ambiguous={self.ambiguous}, "
            f"insufficient={self.insufficient}, "
            f"heartbeat={self.heartbeat}, "
            f"pulscomp={self.pulscomp}, "
            f"multi={self.multi})>"
        )


class EphemerisSource(models.Model):
    """
    Ephemeris source model.

    The model is used to store information about the source of the ephemerides.

    Attributes
    ----------
    model : str
        The model used to generate the ephemerides.
    version : str
        The version of the model.
    author : str
        The author of the model.
    reference : str
        The reference (publication) to the model.
    """

    model = models.CharField(max_length=16)
    version = models.CharField(max_length=16, null=True, blank=True)
    author = models.CharField(max_length=64)
    reference = models.CharField(max_length=64, null=True, blank=True)

    def __str__(self):
        if self.model == 'manual':
            return f'{self.author} ({self.model})'
        return f'{self.model} {self.version}'

    def __repr__(self):
        return (
            f"<EphemerisSource(model='{self.model}', "
            f"version='{self.version}', "
            f"author='{self.author}', "
            f"reference='{self.reference}')>"
        )


def validate_period(period):
    """Raises a ValidationError unless `period` is a positive number."""
    if not 0 < period < float('inf'):
        raise ValidationError('The period must be a positive number.')


class Ephemeris(models.Model):
    date_added = models.DateTimeField('date added', auto_now_add=True)
    source = models.ForeignKey(EphemerisSource, on_delete=models.CASCADE)

    tic = models.ForeignKey(TIC, related_name='ephemerides', on_delete=models.CASCADE)
    # eb = models.ForeignKey(EB, related_name='ephemerides', on_delete=models.CASCADE)

    bjd0 = models.FloatField('bjd0', null=True, blank=True)
    bjd0_uncert = models.FloatField('bjd0 uncertainty', null=True, blank=True)
    period = models.FloatField('orbital period', null=True, blank=True, validators=[validate_period])
    period_uncert = models.FloatField('period uncertainty', null=True, blank=True)

    triage_timestamp = models.DateTimeField('triaged on', null=True, blank=True)
    triage_status = models.CharField(max_length=16, null=False, blank=False, default='triage')
    triage_period = models.CharField(max_length=16, null=False, blank=False, default='period')
    triage_username = models.CharField(max_length=32, null=True, blank=True)

    class Meta:
        verbose_name_plural = 'Ephemerides'

    def __str__(self):
        return '%s + E x %s' % (self.bjd0, self.period)

    def __repr__(self):
        return (
            f"<Ephemeris(date_added={self.date_added}, "
            f"source={self.source}, "
            f"tic={self.tic}, "
            f"bjd0={self.bjd0}, "
            f"bjd0_uncert={self.bjd0_uncert}, "
            f"period={self.period}, "
            f"period_uncert={self.period_uncert}, "
            f"triage_timestamp={self.triage_timestamp}, "
            f"triage_status='{self.triage_status}', "
            f"triage_period='{self.triage_period}', "
            f"triage_username='{self.triage_username}')>"
        )

    def generate_plots(self, static_dir='static/catalog', provenance=None, force_overwrite=False):
        """
        Generate plots for the ephemeris.

        Parameters
        ----------
        static_dir : str, optional, default 'static/catalog'
            The root directory where the static files will be stored.
        provenance : str, optional, default None
            The provenance name to select the data from. If None, all
            provenances will be used.
        force_overwrite : bool, optional, default False
            If True, the method will overwrite existing files.

        Raises
        ------
        FileNotFoundError
            If the TIC's data have not been syndicated.
        ValueError
            If the syndicated file has no light curves, or not the requested provenance.
        """

        bjd0 = self.bjd0 or 0.0
        period = self.period or 1.0

        fname = f'{static_dir}/triage/tic{self.tic.tess_id:010d}.{provenance or "all"}.eph{self.pk:07d}.ph.png'
        if os.path.exists(fname) and not force_overwrite:
            return

        data = backend.load_data(self.tic.tess_id, provenance=provenance)
        if not data:
            raise ValueError(f'no lightcurve data found for TIC {self.tic.tess_id:010d}.')

        os.makedirs(os.path.dirname(fname), exist_ok=True)
        backend.plot_plc(
            filename=fname,
            data=data,
            bjd0=bjd0,
            period=period,
            title=f'TIC {self.tic.tess_id:010d}, period {period:0.4f} days',
            xlabel='Phase',
            ylabel='Normalized PDC flux'
        )


def validate_no_email(value):
    """Refuses a text with an email address in it, as it would be shown on a public page."""
    if re.search(r'[^\s@]+@[^\s@]+\.[^\s@]+', value):
        raise ValidationError('This is shown to everyone, so it cannot contain an email address.')


class DispositionEntry(models.Model):
    """
    An entry in the disposition log of an EB: what the EB was considered to be from
    then on, and why. The log is shown on the page of the TIC to everyone who may see
    the EB, except for who made the entry, which only users who are logged in see.

    The log is only ever added to. A new entry sets the disposition of its EB; one that
    repeats the disposition adds evidence for it. Whoever changes their mind adds another
    entry, so that the log shows how the EB got to where it is. It starts with version
    1.3; what was done before that is in the EB's history.
    """

    eb = models.ForeignKey(EB, on_delete=models.CASCADE, related_name='disposition_log')
    disposition = models.CharField('disposition', max_length=16, choices=Disposition.choices)
    reason = models.TextField('comment', validators=[validate_no_email], help_text='Why: what was looked at, and what it showed. Public.')

    # credit for what the entry rests on, such as someone's message that a star is a false positive:
    attribution = models.CharField('attribution', max_length=200, blank=True, validators=[validate_no_email], help_text='Who found it: a name, and an affiliation. Public.')
    reference = models.CharField('reference', max_length=200, blank=True, validators=[validate_no_email], help_text='Where it is from: a paper, or "priv. comm.". Public.')

    # who made the entry; None if it was a script:
    user = models.ForeignKey(settings.AUTH_USER_MODEL, on_delete=models.SET_NULL, null=True, blank=True, related_name='+')
    date_added = models.DateTimeField('date added', auto_now_add=True)

    class Meta:
        ordering = ['-pk']  # the latest first
        verbose_name = 'disposition log entry'
        verbose_name_plural = 'disposition log entries'

    def save(self, *args, **kwargs):
        if not self._state.adding:
            raise ValueError('The disposition log is only added to; its entries do not change.')
        with transaction.atomic():
            # one entry at a time per EB, so that the EB always shows what its latest entry says:
            EB.objects.select_for_update().only('pk').get(pk=self.eb_id)
            super().save(*args, **kwargs)
            EB.objects.filter(pk=self.eb_id).update(disposition=self.disposition, date_modified=timezone.now())
        self.eb.disposition = self.disposition  # or saving this instance would undo it

    def __str__(self):
        return f'{self.eb}: {self.get_disposition_display()}'

    def __repr__(self):
        return (
            f"<DispositionEntry(eb={self.eb}, "
            f"disposition='{self.disposition}', "
            f"reason='{self.reason}', "
            f"attribution='{self.attribution}', "
            f"reference='{self.reference}', "
            f"user={self.user}, "
            f"date_added={self.date_added})>"
        )


class Comment(models.Model):
    author = models.CharField('author', null=False, blank=False, max_length=32)
    text = models.TextField('text', null=True, blank=True)
    timestamp = models.DateTimeField('commented on')

    ephem = models.ForeignKey(Ephemeris, related_name='comments', null=True, on_delete=models.CASCADE)
    eb = models.ForeignKey(EB, related_name='comments', null=True, on_delete=models.CASCADE)
    tic = models.ForeignKey(TIC, related_name='comments', null=True, on_delete=models.CASCADE)

    def __str__(self):
        return "%s's comment on %s" % (self.author, self.timestamp)

    def __repr__(self):
        return (
            f"<Comment(author='{self.author}', "
            f"text='{self.text}', "
            f"timestamp={self.timestamp}, "
            f"ephem={self.ephem}, "
            f"eb={self.eb}, "
            f"tic={self.tic})>"
        )


class JobQuerySet(models.QuerySet):
    def running(self):
        """The jobs that are still running, without the stale ones (see Job.is_stale)."""
        return self.filter(state='running', updated__gte=timezone.now() - settings.JOB_STALE_AFTER)


class Job(models.Model):
    """
    A task that a user starts from a TIC page and that can outlast the page request.
    It runs in the background (see jobs.py) while the page polls it for its progress.
    It is kept in the database so that whichever worker process answers a poll can
    report it.
    """

    KINDS = {
        'meta': 'metadata refresh',
        'syndicate': 'data syndication',
    }
    STATES = {
        'running': 'running',
        'done': 'done',
        'failed': 'failed',
    }

    id = models.UUIDField(primary_key=True, default=uuid.uuid4, editable=False)
    kind = models.CharField('kind', max_length=16, choices=KINDS)
    tess_id = models.BigIntegerField('TESS ID')  # not a TIC: adding a TIC is a job too
    username = models.CharField('username', max_length=150, blank=True)
    state = models.CharField('state', max_length=8, choices=STATES, default='running')
    steps = models.JSONField('steps', default=list)  # what it has done; the last one is what it is doing
    items_done = models.PositiveIntegerField('items done', null=True, blank=True)  # items of the last step done, if it counts them
    items_total = models.PositiveIntegerField('items total', null=True, blank=True)  # and how many there are
    messages = models.JSONField('messages', default=list)  # [level, text] pairs, for the user
    started = models.DateTimeField('started', auto_now_add=True)
    updated = models.DateTimeField('updated', auto_now=True)

    objects = JobQuerySet.as_manager()

    class Meta:
        ordering = ['-started']

    @property
    def is_stale(self):
        """
        Whether the job is still marked as running but has not updated its row for
        settings.JOB_STALE_AFTER. A running job updates it at every step and every
        downloaded file, so a stale one was interrupted, say by a server restart.
        """
        return self.state == 'running' and self.updated < timezone.now() - settings.JOB_STALE_AFTER

    def __str__(self):
        return f'{self.get_kind_display()} of TIC {self.tess_id} ({self.state})'

    def __repr__(self):
        return (
            f"<Job(kind='{self.kind}', "
            f"tess_id={self.tess_id}, "
            f"state='{self.state}', "
            f"started={self.started})>"
        )


class News(models.Model):
    """An entry of the news page, which shows the published ones, newest first; posted in the admin."""
    date = models.DateField('date', default=timezone.localdate)
    text = models.TextField('text', help_text='Plain text: web addresses become links, and line breaks are kept.')
    published = models.BooleanField('published', default=True, help_text='Only published entries are shown on the news page.')

    class Meta:
        ordering = ['-date', '-pk']
        verbose_name_plural = 'news'

    def __str__(self):
        return f'{self.date}: {self.text[:60]}'

    def __repr__(self):
        return (
            f"<News(date={self.date}, "
            f"published={self.published}, "
            f"text='{self.text[:60]}')>"
        )
