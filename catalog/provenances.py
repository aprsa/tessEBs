import glob
import logging
import os
import re
import string
import time

from fnmatch import fnmatchcase, translate

import numpy as np

from astroquery.mast import ObservationsClass
from astropy.io import fits
from astropy.table import Table
from django.conf import settings

from .progress import Progress
from .remote import SERVICE_ERRORS, with_timeout

logger = logging.getLogger(__name__)

# A light curve download times out when MAST sends nothing for a while (a file may
# take longer than that as a whole), and a file that MAST does not deliver is tried
# again, a few seconds later, before the syndication gives up on it; see the timeouts
# in settings.py. astroquery's shared Observations instance has no timeout for downloads:
_mast = with_timeout(ObservationsClass, settings.MAST_DOWNLOAD_TIMEOUT)


# TESS quality bits (SDPDD Table 32) that MAST lists as "likely of lesser quality":
# 1 attitude tweak, 2 safe mode, 4 coarse point, 8 earth point, 16 argabrightening,
# 32 desaturation event, 128 manual exclude, 512 impulsive outlier, 4096 scattered
# light, 16384 bad calibration. Cadences flagged only with other bits (e.g. 256
# discontinuity corrected, 1024 collateral cosmic ray, 2048 predicted stray light,
# 8192) are usable.
TESS_DEFAULT_BITMASK = 21183

# TASOC corrector flags (Handberg et al. 2021, Table 1): 1 bad pixel data,
# 2 manual exclude, 4 sigma clipped, 8-64 jump corrected, 128 interpolated,
# 256 rejected. The TASOC pipeline default masks only 1 and 2.
TASOC_DEFAULT_BITMASK = 3


class DownloadError(OSError):
    """Raised when MAST does not deliver a light curve file; an OSError, as requests' errors are."""


class Header(str):
    """
    A manifest value that names a header keyword (one value per file) instead
    of a table column; used for provenances that provide a single, per-file
    flux uncertainty.
    """


def mast_data_files(name, pattern):
    """
    The light curve files of provenance `name` in settings.MAST_DATA whose names match
    the glob `pattern`. That is a directory of files that were downloaded from MAST in
    bulk: they are in <provenance>/<subdirectory>/, with any subdirectories (such as one
    for each sector), and keep the names that MAST gave them.

    Returns
    -------
    list of str
        Paths of the files; empty without the directory.
    """
    if not settings.MAST_DATA:
        return []
    return glob.glob(os.path.join(glob.escape(settings.MAST_DATA), name, '*', pattern))


class Provenance:
    """
    Base class for light curve provenances. Each subclass is a manifest that
    describes how to download and read one MAST provenance:

    name : str
        MAST provenance name.
    filename : str
        glob pattern of light curve file names; `{id}` is replaced by the
        TIC attribute named by `object_id`, formatted as in the file names.
    object_id : str
        TIC attribute that identifies the target in file names.
    cols : dict
        'time', 'flux': column name, or a list of names (first present is used);
        'ferr': column name, list of names, Header(keyword) or None if the
            provenance provides no uncertainties (NaNs are reported);
        'flag': None, a column name (any nonzero value marks a bad cadence)
            or a {column: bitmask} dict (cadences with any of the bits set are
            bad; a bitmask of None means any nonzero value is bad). Character
            flags are good if '0' or 'G'.
    time_offset : float
        added to the time column to convert it to BTJD (BJD-2457000).
    flux_in_ppm : bool
        flux and its uncertainty are relative deviations in ppm.
    no_flux : float or None
        value that the flux column holds in cadences without a measurement, if the
        provenance uses one (NaNs always count as such); these cadences are left out.
    """
    name = 'generic'
    filename = None
    fits_extension = 1
    object_id = 'tess_id'
    time_offset = 0.0
    flux_in_ppm = False
    no_flux = None

    def __init__(self):
        pass

    @staticmethod
    def current(names):
        """
        Those of the light curve files `names` that are in use: all of them, unless
        the provenance keeps files that it has since replaced.
        """
        return list(names)

    def of_tic(self, paths, tic):
        """
        Those of the light curve files `paths`, which MAST lists for a TIC, that are of
        the TIC's own Gaia source, where files are named by it: MAST can list a close
        neighbor's too. If the files are of several sources and none is known to be the
        TIC's, there is no telling which one is, and none of them are returned.
        """
        if self.object_id == 'tess_id':
            return list(paths)

        pattern = re.compile(translate(re.sub(r'{id[^}]*}', 'OBJECTID', self.filename)).replace('OBJECTID', r'(\d+)'))
        ids = {path: int(pattern.match(os.path.basename(path))[1]) for path in paths}
        if len(set(ids.values())) < 2:
            return list(paths)
        return [path for path in paths if ids[path] == getattr(tic, self.object_id)]

    def download(self, tess_id, download_dir='static/catalog', progress=None):
        """
        Downloads this provenance's light curves of a TIC from MAST into
        `download_dir`/mastDownload, one file at a time, so that `progress` can
        follow them and a file that times out can be tried again on its own.
        Files that were downloaded before are kept (astroquery compares their
        sizes with MAST's), so a download that failed continues where it stopped.
        Files that settings.MAST_DATA has (see mast_data_files) are not downloaded
        either; they are used where they are.

        Each MAST observation names its light curve file. The observations' full
        product lists say no more about it, and take MAST 10 s or more to put together.

        Returns
        -------
        list of str
            Paths of the light curve files that MAST lists, in the order of their names.

        Raises
        ------
        DownloadError
            If MAST does not deliver a file after settings.MAST_DOWNLOAD_ATTEMPTS attempts.
        """

        progress = progress or Progress()
        progress.step(f'Looking up the {self.name} light curves at MAST')
        obs = _mast.query_criteria(target_name=tess_id, **self.query_filter)

        # the observations include other time series, such as 20-s light curves and data validation files:
        pattern = re.sub(r'{id[^}]*}', '*', self.filename)
        products = sorted(
            (os.path.basename(uri), uri, collection, obs_id)
            for uri, collection, obs_id in ((str(o['dataURL']), str(o['obs_collection']), str(o['obs_id'])) for o in obs)
            if fnmatchcase(os.path.basename(uri), pattern)
        )
        current = self.current(name for name, *_ in products)
        products = [product for product in products if product[0] in current]
        if not products:
            return []

        total = len(products)
        progress.step(f'Downloading the {self.name} light curves', total=total)
        paths = []
        for done, product in enumerate(products):
            progress.advance(done)
            if local := mast_data_files(self.name, product[0]):
                paths.append(local[0])
                continue
            product = Table(rows=[product], names=('productFilename', 'dataURI', 'obs_collection', 'obs_id'))
            paths.append(self._download_file(product, download_dir, progress))
        progress.advance(total)

        return paths

    def _download_file(self, product, download_dir, progress):
        """Downloads the one product in the `product` table, trying again if MAST does not deliver it; returns its path."""

        filename = product['productFilename'][0]
        attempts = settings.MAST_DOWNLOAD_ATTEMPTS
        for attempt in range(1, attempts + 1):
            try:
                manifest = _mast.download_products(product, download_dir=download_dir)
                if manifest['Status'][0] == 'COMPLETE':
                    return str(manifest['Local Path'][0])
                error = manifest['Message'][0] or manifest['Status'][0]
            except SERVICE_ERRORS as exception:
                error = exception

            logger.warning('MAST did not deliver %s (attempt %d of %d): %s', filename, attempt, attempts, error)
            if attempt < attempts:
                progress.note('warning', f'MAST did not deliver {filename} ({error}); trying again.')
                time.sleep(settings.MAST_RETRY_DELAY)

        raise DownloadError(f'MAST did not deliver {filename} in {attempts} attempts; the last error was: {error}')

    def local_files(self, tic):
        """
        Finds a TIC's light curve files in settings.MAST_DATA (see mast_data_files) by the
        TIC or Gaia ID in their names. MAST is not asked whether it has more of them.
        """
        object_id = getattr(tic, self.object_id)
        if object_id is None:
            return []

        by_name = {os.path.basename(f): f for f in mast_data_files(self.name, self.filename.format(id=object_id))}
        return [by_name[name] for name in self.current(sorted(by_name))]

    def files(self, tic, data_dir='static/catalog/mastDownload'):
        """
        Finds a TIC's light curve files among all those ever downloaded. This lists
        the whole of `data_dir`, which takes minutes on a network drive; prefer the
        paths that download() returns.
        """
        object_id = getattr(tic, self.object_id)
        if object_id is None:
            return []

        # MAST downloads each product into <data_dir>/<collection>/<observation>/, and
        # the observation's name holds the object id just as the file names do. Matching
        # the directory names first spares listing every directory.
        id_format = next(spec for _, field, spec, _ in string.Formatter().parse(self.filename) if field == 'id')
        pattern = self.filename.format(id=object_id)
        fits_list = glob.glob(f'{data_dir}/*/*{format(object_id, id_format)}*/{pattern}')

        # guard against the same product downloaded into more than one directory:
        by_name = {os.path.basename(f): f for f in sorted(fits_list)}
        return [by_name[name] for name in self.current(sorted(by_name))]

    @staticmethod
    def _column(data, names, fits_file):
        # some provenances have multiple column names based on the version.
        if isinstance(names, str):
            names = [names]
        for name in names:
            if name in data.columns.names:
                return np.array(data[name], dtype=np.float64)
        raise ValueError(f'none of the columns {names} found in {fits_file}.')

    def _errors(self, hdul, data, fits_file):
        ferr = self.cols['ferr']
        if ferr is None:
            return np.full(len(data), np.nan)
        if isinstance(ferr, Header):
            value = hdul[self.fits_extension].header.get(ferr, hdul[0].header.get(ferr))
            return np.full(len(data), np.nan if value is None else float(value))
        return self._column(data, ferr, fits_file)

    def _good_cadences(self, data):
        good = np.ones(len(data), dtype=bool)

        flag = self.cols['flag']
        if flag is None:
            return good
        if isinstance(flag, str):
            flag = {flag: None}

        for column, bitmask in flag.items():
            flags = np.asarray(data[column])
            if flags.dtype.kind in 'SU':
                good &= np.isin(np.char.strip(flags.astype(str)), ['0', 'G'])
            elif bitmask is None:
                good &= flags == 0
            else:
                good &= (flags.astype(np.int64) & bitmask) == 0

        return good

    def lc(self, tic, data_dir='static/catalog/mastDownload', files=None, **kwargs):
        """
        Reads a TIC's light curve from `files`, the paths that download() returned,
        or from those that files() finds in `data_dir` if not given. Files of another
        star (see of_tic) are left out, and so are files without valid data, i.e. whose
        usable fluxes are all the same.

        Returns
        -------
        tuple of ndarray
            Times, fluxes and flux uncertainties, sorted by time.
        """
        normalize = kwargs.get('normalize', True)
        remove_nans = kwargs.get('remove_nans', True)

        all_times, all_fluxes, all_ferrs = [], [], []

        for fits_file in self.files(tic, data_dir=data_dir) if files is None else self.of_tic(files, tic):
            with fits.open(fits_file) as hdul:
                try:
                    data = hdul[self.fits_extension].data
                except Exception as e:
                    print(f'Error reading {fits_file}: {e}')
                    continue

                times = self._column(data, self.cols['time'], fits_file) + self.time_offset
                fluxes = self._column(data, self.cols['flux'], fits_file)
                ferrs = self._errors(hdul, data, fits_file)
                good = self._good_cadences(data)

            if self.no_flux is not None:
                good &= fluxes != self.no_flux

            if self.flux_in_ppm:
                fluxes = 1.0 + 1e-6 * fluxes
                ferrs = 1e-6 * ferrs

            # remove bad quality flags:
            times, fluxes, ferrs = times[good], fluxes[good], ferrs[good]

            if remove_nans:
                mask = np.isfinite(times) & np.isfinite(fluxes)
                # uncertainties that are missing or come from the header do not invalidate the cadence:
                if self.cols['ferr'] is not None and not isinstance(self.cols['ferr'], Header):
                    mask &= np.isfinite(ferrs)
                times, fluxes, ferrs = times[mask], fluxes[mask], ferrs[mask]

            valid = fluxes[np.isfinite(fluxes)]
            if len(valid) == 0 or (len(valid) > 1 and np.ptp(valid) == 0):
                continue

            if normalize:
                mean_flux = np.nanmean(fluxes)
                ferrs /= mean_flux
                fluxes /= mean_flux

            all_times.append(times)
            all_fluxes.append(fluxes)
            all_ferrs.append(ferrs)

        if len(all_times) == 0:  # MAST has no files of this provenance, or none with valid data
            return np.array([]), np.array([]), np.array([])

        all_times = np.concatenate(all_times)
        all_fluxes = np.concatenate(all_fluxes)
        all_ferrs = np.concatenate(all_ferrs)

        # sort by time:
        s = np.argsort(all_times)

        return all_times[s], all_fluxes[s], all_ferrs[s]


class SPOCProvenance(Provenance):
    name = 'SPOC'
    # 2-min cadence; the 20-s light curves end in -a_fast-lc.fits:
    filename = 'tess*-s????-{id:016d}-????-s_lc.fits'
    fits_extension = 1

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'SPOC',
    }
    cols = {
        'time': 'TIME',
        'flux': 'SAP_FLUX',
        'ferr': 'SAP_FLUX_ERR',
        'flag': {'QUALITY': TESS_DEFAULT_BITMASK},
    }


class TESSSPOCProvenance(Provenance):
    name = 'TESS-SPOC'
    filename = 'hlsp_tess-spoc_tess_phot_{id:016d}-s????_tess_v*_lc.fits'
    fits_extension = 1

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'TESS-SPOC',
    }
    cols = {
        'time': 'TIME',
        'flux': 'PDCSAP_FLUX',
        'ferr': 'PDCSAP_FLUX_ERR',
        'flag': {'QUALITY': TESS_DEFAULT_BITMASK},
    }


class QLPProvenance(Provenance):
    name = 'QLP'
    filename = 'hlsp_qlp_tess_ffi_s????-{id:016d}_tess_v*_llc.fits'
    fits_extension = 1

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'QLP',
    }
    # all QLP fluxes are normalized; the only uncertainty column belongs to the
    # detrended flux (KSPSAP_* in sectors 1-55, DET_* from sector 56 on):
    cols = {
        'time': 'TIME',
        'flux': ['SAP_FLUX'],
        'ferr': ['DET_FLUX_ERR', 'KSPSAP_FLUX_ERR'],
        # QLP's own low-precision flag is 4096 in sectors 1-55 and 2**30 since:
        'flag': {'QUALITY': TESS_DEFAULT_BITMASK | 2**30},
    }

    @staticmethod
    def current(names):
        # QLP has released some sectors (74-79) again; each version of a sector holds all of its
        # cadences, so only the latest one counts:
        version = re.compile(r'_v(\d+)_')
        latest = {version.sub('_', name): name for name in sorted(names, key=lambda name: int(version.search(name)[1]))}
        return sorted(latest.values())


class GSFCEleanorLiteProvenance(Provenance):
    name = 'GSFC-ELEANOR-LITE'
    filename = 'hlsp_gsfc-eleanor-lite_tess_ffi_s????-{id:016d}_tess_v*_lc.fits'
    fits_extension = 1

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'GSFC-ELEANOR-LITE',
    }
    cols = {
        'time': 'TIME',
        'flux': 'CORR_FLUX',
        'ferr': 'FLUX_ERR',
        'flag': 'QUALITY',  # eleanor recommends quality == 0
    }


class TGLCProvenance(Provenance):
    name = 'TGLC'
    # TGLC file names use the Gaia DR3 id:
    filename = 'hlsp_tglc_tess_ffi_gaiaid-{id}-s????-cam?-ccd?_tess_v*_llc.fits'
    fits_extension = 1
    object_id = 'gaia_dr3_id'

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'TGLC',
    }
    # TGLC has no per-cadence uncertainties, only a per-file scatter of each flux:
    cols = {
        'time': 'time',
        'flux': 'aperture_flux',
        'ferr': Header('APER_ERR'),
        'flag': {'TESS_flags': None, 'TGLC_flags': None},
    }


class T16Provenance(Provenance):
    name = 'T16'
    # T16 file names use the Gaia DR2 id:
    filename = 'hlsp_t16_tess_ffi_s????-cam?-ccd?-{id:020d}_tess_v*_llc.fits'
    fits_extension = 1
    object_id = 'gaia_id'

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'T16',
    }
    cols = {
        'time': 'TMID_BJD',
        'flux': 'IFL1',
        'ferr': 'IFE1',
        'flag': None
    }


class CDIPSProvenance(Provenance):
    name = 'CDIPS'
    # CDIPS file names use the Gaia DR2 id:
    filename = 'hlsp_cdips_tess_ffi_gaiatwo{id:022d}-s????-cam?-ccd?_tess_v*_llc.fits'
    fits_extension = 1
    object_id = 'gaia_id'
    # TMID_BJD is the full BJD (BJDREFI = 0):
    time_offset = -2457000.0

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'CDIPS',
    }
    cols = {
        'time': 'TMID_BJD',
        'flux': 'IFL1',
        'ferr': 'IFE1',
        'flag': 'IRQ1'
    }


class TASOCProvenance(Provenance):
    name = 'TASOC'
    filename = 'hlsp_tasoc_tess_*_tic{id:011d}-s????-cam?-ccd?-c????_tess_v*-lc.fits'
    fits_extension = 1
    # FLUX_CORR and FLUX_CORR_ERR are in ppm:
    flux_in_ppm = True

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'TASOC',
    }
    cols = {
        'time': 'TIME',
        'flux': 'FLUX_CORR',
        'ferr': 'FLUX_CORR_ERR',
        'flag': {'QUALITY': TASOC_DEFAULT_BITMASK},
    }

    def files(self, tic, data_dir='static/catalog/mastDownload'):
        # CBV-corrected light curves exist for both cadences; ensemble-corrected
        # ones only for some 1800-s light curves, as an alternative correction of
        # the same photometry. Use the CBV one and fall back to the ensemble one
        # only where the CBV one is missing.
        fits_list = super().files(tic, data_dir=data_dir)
        names = {os.path.basename(f) for f in fits_list}
        return [
            f for f in fits_list
            if not (f.endswith('_ens-lc.fits') and os.path.basename(f).replace('_ens-lc.fits', '_cbv-lc.fits') in names)
        ]


class DiamanteProvenance(Provenance):
    name = 'DIAMANTE'
    filename = 'hlsp_diamante_tess_lightcurve_tic-{id:016d}_tess_v*_llc.fits'
    fits_extension = 1

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'DIAMANTE',
    }
    cols = {
        'time': 'BTJD',
        'flux': 'LC1_AP1',
        'ferr': 'ELC1_AP1',
        'flag': 'FLAG_AP1',  # flagged cadences hold placeholder values
    }


class PathosProvenance(Provenance):
    name = 'PATHOS'
    filename = 'hlsp_pathos_tess_lightcurve_tic-{id:010d}-s????_tess_v*_llc.fits'
    fits_extension = 1

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'PATHOS',
    }
    # PATHOS provides no flux uncertainties. Fluxes are in e-/s, and exactly 1 where a star could not be measured:
    no_flux = 1.0
    cols = {
        'time': 'TIME',
        'flux': ['PSF_FLUX_COR', 'AP1_FLUX_COR'],
        'ferr': None,
        'flag': 'DQUALITY',
    }


class TARSProvenance(Provenance):
    name = 'TARS'
    filename = 'hlsp_tars_tess_ffi_s????-{id:016d}_tess_v*_lc.fits'
    fits_extension = 1

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'TARS',
    }
    # TARS provides normalized flux only, without uncertainties or quality flags:
    cols = {
        'time': 'TIME',
        'flux': 'FLUX',
        'ferr': None,
        'flag': None,
    }



class HaloTESSProvenance(Provenance):
    name = 'HALO-TESS'
    filename = 'hlsp_halo-tess_tess_ffi_{id}-s????_tess_v*_lc.fits'
    fits_extension = 1

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'HALO-TESS',
    }
    # HALO-TESS files have a FLUX_ERR column, but it holds only NaNs:
    cols = {
        'time': 'TIME',
        'flux': 'FLUX',
        'ferr': None,
        'flag': {'QUALITY': TESS_DEFAULT_BITMASK},
    }


class TESSYSOProvenance(Provenance):
    name = 'TESS-YSO'
    filename = 'hlsp_tess-yso_tess_ffi_s????-tic{id:016d}_tess_v*_lc.fits'
    fits_extension = 1

    query_filter = {
        'dataproduct_type': 'timeseries',
        'project': 'TESS',
        'provenance_name': 'TESS-YSO',
    }
    # QUALITY holds SPOC's bits; the cadences it flags include placeholders (FLUX 0, FLUX_ERR 99.999):
    cols = {
        'time': 'TIME',
        'flux': 'FLUX',
        'ferr': 'FLUX_ERR',
        'flag': {'QUALITY': TESS_DEFAULT_BITMASK},
    }


class VUFFIEBProvenance(Provenance):
    """
    The full-frame-image light curves of the FFI EBs (Pawar et al.), made at Villanova
    University (VU), which their ephemerides were measured on. MAST does not have them yet:
    they are a local data set in settings.VU_FFIEB_DATA, with a file for each TIC and sector
    in subdirectories named by the last three digits of the TIC.

    All of them are normalized to a median of 1 and hold good cadences only.
    """
    name = 'VU_FFIEB'
    filename = 'hlsp_vu-ffieb_tess_ffi_s????-{id:016d}_tess_v*_lc.fits'
    fits_extension = 1

    cols = {
        'time': 'TIME',
        'flux': 'FLUX',
        'ferr': 'FLUX_ERR',
        'flag': None,
    }

    def download(self, tess_id, download_dir=None, progress=None):
        """
        There is nothing to download: finds the TIC's light curve files.

        Returns
        -------
        list of str
            Paths of the files, in the order of their sectors; empty if the data set does not have the TIC.

        Raises
        ------
        ValueError
            If this installation does not have the data set.
        """
        progress = progress or Progress()
        progress.step(f'Looking up the {self.name} light curves')

        data_dir = settings.VU_FFIEB_DATA
        # an empty directory is a network drive that is not mounted, not a data set without the TIC:
        if not data_dir or not os.path.isdir(data_dir) or not os.listdir(data_dir):
            raise ValueError(f'the {self.name} light curves are not available here (see VU_FFIEB_DATA in .env.example)')

        return sorted(glob.glob(os.path.join(glob.escape(data_dir), f'{tess_id % 1000:03d}', self.filename.format(id=tess_id))))

    def files(self, tic, data_dir=None):
        return self.download(tic.tess_id)

    def lc(self, tic, data_dir=None, files=None, **kwargs):
        # they are normalized already, to the median; the mean depends on how much of a sector is in eclipse:
        return super().lc(tic, files=self.files(tic) if files is None else files, **{**kwargs, 'normalize': False})


def supported_provenances():
    """The names of the provenances the site can read."""
    return {provenance.name for provenance in Provenance.__subclasses__()}


def get_provenance(name):
    all_provenances = Provenance.__subclasses__()
    for provenance in all_provenances:
        if provenance.name == name:
            return provenance()
    raise ValueError(f'Provenance subclass for {name} not found.')


# the provenances that the pages of a TIC open with, if it has them; otherwise it is the first one it has:
PREFERRED = ('TESS-SPOC', 'VU_FFIEB')


def by_preference(names):
    """The provenance `names` as a list, with those in PREFERRED first and the others in the order they were in."""
    return sorted(names, key=lambda name: PREFERRED.index(name) if name in PREFERRED else len(PREFERRED))
