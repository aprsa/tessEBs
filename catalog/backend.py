import logging
import os
import re
import sqlite3
import numpy as np
import time
from contextlib import closing

from astroquery.exceptions import RemoteServiceError
from astroquery.mast import CatalogsClass, ObservationsClass, TesscutClass
from astroquery.simbad import SimbadClass, conf as simbad_conf
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from django.conf import settings
from django.utils.text import get_text_list

from . import geometry
from . import provenances
from .progress import Progress
from .remote import SERVICE_ERRORS, ask_mast, with_timeout as _with_timeout

logger = logging.getLogger(__name__)


class ServiceUnavailable(Exception):
    """
    Raised when a remote service does not answer on any of its servers.

    Parameters
    ----------
    service : str
        Name of the service, such as 'MAST' or 'SIMBAD'.
    errors : dict
        What went wrong, keyed by the server that was tried.
    """

    def __init__(self, service, errors):
        self.errors = errors
        super().__init__(f'{service} is not responding at {" and ".join(errors)}')


# Every request of a metadata lookup gets a (connect, read) timeout instead of
# astroquery's default of none. These are separate instances from astroquery's shared
# ones, and from the one that downloads light curves (provenances.py), so that these
# timeouts only apply to lookups:
_mast_catalogs = _with_timeout(CatalogsClass, settings.MAST_LOOKUP_TIMEOUT)
_mast_observations = _with_timeout(ObservationsClass, settings.MAST_LOOKUP_TIMEOUT)
_mast_tesscut = _with_timeout(TesscutClass, settings.MAST_LOOKUP_TIMEOUT)

# the triage page waits for the answer, so this one gives up before the proxy would:
_mast_neighbors = _with_timeout(CatalogsClass, (5, 30), query_timeout=30)

# a SIMBAD client for each mirror that astroquery knows, in its order of preference:
_simbad_mirrors = {server: _with_timeout(SimbadClass, settings.SIMBAD_TIMEOUT) for server in simbad_conf.servers_list}
for _server, _client in _simbad_mirrors.items():
    _client.server = _server

# SIMBAD identifiers of the catalogs we cross-match with; SIMBAD pads some
# identifiers with extra spaces, and ASAS-SN names (ASASSN-V ...) are not ASAS:
CROSS_IDS = {
    'asas_id': (re.compile(r'^ASAS\s+J?(\S+)$'), str),  # stored without the leading J
    'kepler_id': (re.compile(r'^KIC\s+(\d+)$'), int),
    'gaia_dr3_id': (re.compile(r'^Gaia\s+DR3\s+(\d+)$'), int),
}


def bjd2phase(times, bjd0, period, pshift=0.0):
    """
    Convert BJD times to phase.

    Parameters
    ----------
    times : ndarray
        BJD times.
    bjd0 : float
        BJD of the first primary eclipse.
    period : float
        Period of the binary star.
    pshift : float, optional, default=0.0
        Phase shift.

    Returns
    -------
    phases : ndarray
        Phases of the binary star.
    """

    phases = -0.5+((times-bjd0-(pshift+0.5)*period) % period) / period
    return phases


def query_simbad_ids(tess_id):
    """
    Looks up all identifiers that SIMBAD lists for a TIC, trying each SIMBAD
    mirror in turn until one answers.

    Parameters
    ----------
    tess_id : int
        TESS ID of the target.

    Returns
    -------
    list of str
        SIMBAD identifiers of the target; empty if SIMBAD does not know it.

    Raises
    ------
    ServiceUnavailable
        If none of the mirrors answers.
    """

    errors = {}
    for server, client in _simbad_mirrors.items():
        try:
            return [str(ident).strip() for ident in client.query_objectids(f'TIC {int(tess_id)}')['id']]
        except SERVICE_ERRORS as error:
            errors[server] = error

    logger.warning('SIMBAD lookup of TIC %s failed: %s', tess_id, errors)
    raise ServiceUnavailable('SIMBAD', errors)


def parse_cross_ids(idents):
    """
    Picks the ASAS, KIC and Gaia DR3 designations from a list of SIMBAD identifiers.

    Returns
    -------
    dict
        The designations keyed by TIC field name; None for those not found.
    """

    cross_ids = dict.fromkeys(CROSS_IDS)
    for ident in idents:
        for field, (pattern, convert) in CROSS_IDS.items():
            match = pattern.match(ident)
            if match:
                cross_ids[field] = convert(match.group(1))
    return cross_ids


def tic_gaia_dr3_id(tess_id):
    """
    Looks up the Gaia DR3 id of a TIC in the local TIC - Gaia DR2 - DR3
    crossmatch, an SQLite database at settings.TIC_GAIA_XMATCH.

    Returns
    -------
    int or None
        The Gaia DR3 id; None if the crossmatch has none for this TIC.

    Raises
    ------
    sqlite3.Error
        If the crossmatch cannot be read.
    """

    # the crossmatch is never written to, so it is opened as immutable (no locking, which also suits NFS):
    with closing(sqlite3.connect(f'file:{settings.TIC_GAIA_XMATCH}?mode=ro&immutable=1', uri=True)) as con:
        row = con.execute('SELECT gaia_dr3_id FROM tic_gaia WHERE tess_id = ?', (int(tess_id),)).fetchone()
    return row[0] if row else None


def _tic_value(entry, column):
    """
    The value of `column` in the first row of a MAST TIC query, or None if the
    row has no value there: the column is missing, or the value is masked or NaN.
    """
    if column not in entry.colnames:
        return None
    value = entry[column][0]
    if np.ma.is_masked(value):
        return None
    if isinstance(value, (float, np.floating)) and np.isnan(value):
        return None
    return value


def download_meta(tess_id, progress=None):
    """
    Downloads metadata for a given TESS ID from MAST and SIMBAD.

    MAST is required, so requests that it fails are made again (see
    remote.ask_mast). The Gaia DR3 id comes from the local TIC - Gaia
    crossmatch (see `tic_gaia_dr3_id`), or from SIMBAD when the crossmatch has
    none. SIMBAD also provides the ASAS and KIC designations. If none of its
    mirrors answers, the KIC designation comes from the TIC entry instead, the
    ASAS one is None, and `warnings` says what is missing.

    A value that the TIC entry lacks is None. An overloaded MAST has answered
    with columns left out; those are None too, and `warnings` names them. An
    answer without the coordinates counts as MAST not answering, since the
    sectors are looked up by position.

    Parameters
    ----------
    tess_id : int
        TESS ID of the target.
    progress : progress.Progress, optional
        Where to report each lookup as it starts.

    Returns
    -------
    dict
        Dictionary with metadata, including `warnings`, a list of messages
        about what could not be looked up.

    Raises
    ------
    ServiceUnavailable
        If MAST does not answer.
    """

    # the metadata that download_meta() takes from the MAST TIC entry, by the column it comes from:
    TIC_COLUMNS = {
        'ra': 'ra',
        'dec': 'dec',
        'glon': 'gallong',
        'glat': 'gallat',
        'Tmag': 'Tmag',
        'teff': 'Teff',
        'logg': 'logg',
        'abun': 'MH',
        'pmra': 'pmRA',
        'pmdec': 'pmDEC',
        'gaia_id': 'GAIA',
    }

    progress = progress or Progress()
    try:
        progress.step('Looking up the TIC at MAST')
        mast_entry = ask_mast(lambda: _mast_catalogs.query_criteria(catalog='TIC', ID=tess_id), 'look up the TIC', progress)
        if len(mast_entry) == 0:
            return {
                'status': 'error',
                'message': 'No entry found in MAST database.'
            }

        values = {name: _tic_value(mast_entry, column) for name, column in TIC_COLUMNS.items()}
        if values['ra'] is None or values['dec'] is None:
            raise RemoteServiceError('the TIC entry came without its coordinates')

        # TESScut finds sectors by position only; passing the TIC row's coordinates
        # skips astroquery's name resolver, which has no timeout and would return
        # these same coordinates anyway:
        coordinates = SkyCoord(values['ra'], values['dec'], unit='deg')
        progress.step('Finding the TESS sectors that observed it')
        observed = ask_mast(lambda: _mast_tesscut.get_sectors(coordinates=coordinates), 'find the sectors', progress)
        sectors = [int(s) for s in observed['sector'].data]
        progress.step('Listing its light curve provenances at MAST')
        light_curves = ask_mast(
            lambda: _mast_observations.query_criteria(target_name=tess_id, dataproduct_type='timeseries', project='TESS'),
            'list the light curve provenances', progress,
        )
        provenances = [str(provenance) for provenance in set(light_curves['provenance_name'])]
    except SERVICE_ERRORS as error:
        logger.warning('MAST lookup of TIC %s failed: %s', tess_id, error)
        raise ServiceUnavailable('MAST', {'mast.stsci.edu': error}) from error

    try:
        values['gaia_id'] = None if values['gaia_id'] is None else int(values['gaia_id'])
    except ValueError:  # not a number, such as an empty string
        values['gaia_id'] = None

    warnings = []
    left_out = [column for column in TIC_COLUMNS.values() if column not in mast_entry.colnames]
    if left_out:
        logger.warning('MAST answered for TIC %s without the columns %s', tess_id, ', '.join(left_out))
        warnings.append(
            f'MAST left {", ".join(left_out)} out of its answer, so {"they were" if len(left_out) > 1 else "it was"} '
            'not updated; please try again later.'
        )

    progress.step('Looking up its Gaia DR3 ID in the TIC - Gaia crossmatch')
    try:
        gaia_dr3_id = tic_gaia_dr3_id(tess_id)
    except sqlite3.Error as error:
        logger.warning('TIC - Gaia crossmatch %s could not be read: %s', settings.TIC_GAIA_XMATCH, error)
        gaia_dr3_id = None

    progress.step('Looking up its other designations at SIMBAD')
    try:
        cross_ids = parse_cross_ids(query_simbad_ids(tess_id))
    except ServiceUnavailable as error:
        # the TIC entry has the KIC designation too, but nothing else has all the ASAS ones:
        cross_ids = {**dict.fromkeys(CROSS_IDS), 'kepler_id': _tic_value(mast_entry, 'KIC')}
        missing = ['ASAS']
        if 'KIC' not in mast_entry.colnames:
            missing.append('KIC')
        if gaia_dr3_id is None:
            missing.append('Gaia DR3')
        warnings.append(
            f'{error}, so the {get_text_list(missing, "and")} designation{"s" if len(missing) > 1 else ""} '
            'could not be looked up; please try again later.'
        )
    asas_id = cross_ids['asas_id']
    kepler_id = cross_ids['kepler_id']
    if gaia_dr3_id is None:
        gaia_dr3_id = cross_ids['gaia_dr3_id']

    meta = {
        'status': 'success',
        **values,
        'asas_id': asas_id,
        'kepler_id': kepler_id,
        'gaia_dr3_id': gaia_dr3_id,
        'sectors': sectors,
        'provenances': provenances,
        'warnings': warnings,
    }

    # convert numpy types to native for json serialization:
    for key, value in meta.items():
        if isinstance(value, np.generic):
            meta[key] = value.item()

    return meta


def is_placeholder(lc):
    """
    Whether the light curve table `lc` is the single row of NaNs that versions
    before 1.1.3 syndicated for a provenance whose light curves they could not read.
    """
    return len(lc) == 1 and np.isnan(lc['times'][0])


def _syndicated_tables(fname):
    """
    The light curve tables of the syndicated file `fname` (none if it does not exist),
    by provenance, each with its periodogram table, or None if it has none. Left out
    are provenances that the file lists but lacks, and placeholders (see is_placeholder).
    """
    tables = {}
    if not os.path.exists(fname):
        return tables

    with fits.open(fname, memmap=False) as hdul:
        for name in hdul[0].header['PROVS'].split(','):
            if name not in hdul or is_placeholder(hdul[name].data):
                continue
            spd = hdul[name + '-SPD'] if name + '-SPD' in hdul else None
            tables[name] = (
                fits.BinTableHDU(hdul[name].data, hdul[name].header),
                None if spd is None else fits.BinTableHDU(spd.data, spd.header),
            )
    return tables


def provenances_to_syndicate(tic, dest_dir='static/catalog/lc_data'):
    """
    The provenances of a TIC that syndicate_data() would download and read again,
    without `force_overwrite`: those its syndicated file lacks, or holds as a
    placeholder (see is_placeholder); all of them if the TIC was never syndicated.
    """
    tables = _syndicated_tables(f'{dest_dir}/tic{tic.tess_id:010d}.fits')
    return [name for name in tic.provenances.values_list('name', flat=True) if name not in tables]


def syndicate_data(tic, dest_dir='static/catalog/lc_data', force_overwrite=False, progress=None, prefer_local=False):
    """
    Syndicates the light curves of every provenance of a TIC into a single FITS
    file, one table per provenance, downloading them from MAST (files that were
    downloaded before are kept). A provenance that MAST has nothing usable for
    gets an empty table.

    An existing file keeps the light curves it already has, and their periodograms:
    only the provenances that provenances_to_syndicate() lists are downloaded and
    read again, so syndicating again also repairs files written by older versions.
    With `force_overwrite`, all of them are.

    With `prefer_local`, the light curves in settings.MAST_DATA are taken to be all
    there are: MAST is only asked for the provenances that it has nothing of. This is for
    syndicating many TICs right after their files were downloaded in bulk; sectors that
    MAST has added since would be missed.

    The new file replaces the old one only once it is complete, so a download
    that fails leaves the old file as it was.

    Returns
    -------
    str
        Path to the syndicated file.

    Raises
    ------
    ValueError
        If the TIC has no provenances.
    remote.MASTError
        If MAST does not list or deliver the light curves (an OSError, so one of SERVICE_ERRORS).
    """

    progress = progress or Progress()
    fname = f'{dest_dir}/tic{tic.tess_id:010d}.fits'
    names = list(tic.provenances.values_list('name', flat=True))
    kept = {} if force_overwrite else _syndicated_tables(fname)
    if not force_overwrite and os.path.exists(fname) and set(names) <= set(kept):
        progress.step('The syndicated file is up to date: it has the light curves of all the provenances')
        return fname

    # the method assumes that provenances are up to date.
    if not names:
        raise ValueError(f'no provenances found for TIC {tic.tess_id:010d}')

    lcs, spds = [], []
    for name in names:
        if name in kept:
            lc, spd = kept[name]
        else:
            provenance = provenances.get_provenance(name)
            files = provenance.local_files(tic) if prefer_local else []
            if not files:
                files = provenance.download(tess_id=tic.tess_id, progress=progress)
            progress.step(f'Reading the {name} light curves')
            data = np.array(provenance.lc(tic=tic, files=files), dtype=np.float64).T
            lc, spd = fits.table_to_hdu(Table(data, names=('times', 'fluxes', 'ferrs'), meta={'extname': name})), None
        lcs.append(lc)
        if spd is not None:
            spds.append(spd)

    header = fits.Header()
    header['timestmp'] = time.ctime()  # for versioning purposes
    header['provs'] = ','.join(names)

    progress.step('Writing the syndicated file')
    partial = f'{fname}.part'
    fits.HDUList([fits.PrimaryHDU(header=header), *lcs, *spds]).writeto(partial, overwrite=True)
    os.replace(partial, fname)

    return fname


def load_data(tess_id, datatype='lc', provenance=None, data_dir='static/catalog/lc_data'):
    """
    Load data from a FITS file.

    Parameters
    ----------
    tess_id : int
        TESS ID of the target.
    datatype : str
        Data type of the target (e.g. 'lc', 'spd').
    provenance : str
        Provenance name. If None, all provenances are used.
    data_dir : str
        Directory where the FITS file is located.

    Returns
    -------
    data : dict
        Dictionary containing data arrays with provenance names as keys. Without
        a provenance, a provenance that the file lists but has no data of the
        requested type for is left out.

    Raises
    ------
    FileNotFoundError
        If the FITS file does not exist.
    ValueError
        If the provenance is not found in the FITS file.
        If the data type is not recognized.
    """

    filename = f'{data_dir}/tic{tess_id:010d}.fits'
    if not os.path.exists(filename):
        raise FileNotFoundError(f'File {filename} not found.')

    result = {}
    with fits.open(f'{data_dir}/tic{tess_id:010d}.fits') as hdul:
        # get all provenances in the fits file:
        provenances = list(hdul[0].header['PROVS'].split(','))

        # if provenance is given, use it; otherwise include all provenances:
        if provenance is not None:
            if provenance not in provenances:
                raise ValueError(f'Provenance {provenance} not found in file {filename}.')

            if datatype == 'lc':
                result[provenance] = hdul[provenance].data
            elif datatype == 'spd':
                result[provenance] = hdul[provenance+'-SPD'].data
            else:
                raise ValueError(f'load_data(): data type {datatype} not recognized.')
        else:
            for prov in provenances:
                if datatype == 'lc':
                    extname = prov
                elif datatype == 'spd':
                    extname = prov+'-SPD'
                else:
                    raise ValueError(f'load_data(): data type {datatype} not recognized.')
                if extname in hdul:  # an empty light curve has no periodogram, and older files can lack light curves
                    result[prov] = hdul[extname].data

        return result


def neighbors(ra, dec, radius):
    """
    Looks up the stars around a position in the TIC at MAST. Entries that the TIC marks as
    artifacts or duplicates, extended objects and stars without a TESS magnitude are left out.

    Parameters
    ----------
    ra, dec : float
        The position, in degrees.
    radius : float
        How far from it to look, in arcsec.

    Returns
    -------
    list of dict
        The `tess_id`, `ra`, `dec` and `Tmag` of each star.

    Raises
    ------
    ServiceUnavailable
        If MAST does not answer; it is only asked once, as a page waits for the answer.
    """
    try:
        table = _mast_neighbors.query_region(SkyCoord(ra, dec, unit='deg'), radius=radius / 3600, catalog='TIC')
    except SERVICE_ERRORS as error:
        logger.warning('MAST did not list the stars around %s, %s: %s', ra, dec, error)
        raise ServiceUnavailable('MAST', {'mast.stsci.edu': error}) from error

    def is_star(row):
        disposition = row['disposition']
        return (
            str(row['objType']) == 'STAR' and (np.ma.is_masked(disposition) or not str(disposition).strip())
            and not np.ma.is_masked(row['Tmag']) and np.isfinite(row['Tmag'])
        )

    return [
        {'tess_id': int(row['ID']), 'ra': float(row['ra']), 'dec': float(row['dec']), 'Tmag': float(row['Tmag'])}
        for row in table if is_star(row)
    ]


def eclipse_depth(tess_id, provenance, bjd0, period, start=None, end=None, data_dir='static/catalog/lc_data'):
    """
    How deep the eclipse at phase 0 is in a syndicated light curve: the drop of the median
    flux at mid-eclipse below that of the phases without a primary eclipse. It only takes
    an ephemeris, so that it can be measured on any star in the same way, whether or not
    the star shows the eclipses; see fit_geometry() for the shape of the eclipses.

    Parameters
    ----------
    tess_id : int
        TESS ID of the target.
    provenance : str
        The provenance of the light curve.
    bjd0, period : float
        The ephemeris.
    start, end : float, optional
        The times to use, in the units of the light curve (BJD-2457000); by default all of them.
    data_dir : str
        Directory where the FITS file is located.

    Returns
    -------
    depth : float or None
        The depth, as a fraction of the flux; None if there are too few points to tell.
    uncertainty : float or None
        How well the scatter of the points lets the depth be known.

    Raises
    ------
    FileNotFoundError, KeyError, ValueError
        If there is no such light curve; see load_data().
    """
    lc = load_data(tess_id, provenance=provenance, data_dir=data_dir)[provenance]
    times, fluxes = (np.asarray(lc[column], dtype=np.float64) for column in ('times', 'fluxes'))
    usable = np.isfinite(times) & np.isfinite(fluxes)
    usable &= (times >= (-np.inf if start is None else start)) & (times <= (np.inf if end is None else end))
    fluxes, phases = fluxes[usable], np.abs(bjd2phase(times[usable], bjd0, period))

    # mid-eclipse is within 0.004 of phase 0, but no more than an hour, as long periods have short eclipses in phase:
    eclipsed = fluxes[phases < min(0.004, 1 / 24 / period)]
    others = fluxes[(phases > 0.05) & (phases < 0.4)]
    if len(eclipsed) < 5 or len(others) < 5 or not np.median(others):
        return None, None
    flux = np.median(others)
    scatter = 1.4826 * np.median(np.abs(eclipsed - np.median(eclipsed)))  # as a standard deviation
    return float(1 - np.median(eclipsed) / flux), float(1.25 * scatter / np.sqrt(len(eclipsed)) / flux)


def syndicated_provenances(tess_id, data_dir='static/catalog/lc_data'):
    """
    The names of the provenances with data in the syndicated file of a TIC, in the order
    that the file lists them; none if there is no file. Only its headers are read. The
    metadata lists all provenances that MAST has for the TIC, syndicated or not.
    """
    filename = f'{data_dir}/tic{tess_id:010d}.fits'
    if not os.path.exists(filename):
        return []
    with fits.open(filename) as hdul:
        return [
            name for name in hdul[0].header['PROVS'].split(',')
            if name in hdul and hdul[name].header['NAXIS2'] > 1  # not empty, nor a placeholder (see is_placeholder)
        ]


def fit_geometry(tess_id, ephemeris, provenance=None, time_ranges=None, data_dir='static/catalog/lc_data'):
    """
    Fits the geometric models (see geometry.py) to a syndicated light curve.

    Parameters
    ----------
    tess_id : int
        TESS ID of the target.
    ephemeris : Ephemeris
        The ephemeris to fold the light curve with.
    provenance : str, optional
        The provenance of the light curve; by default the one that the pages of the TIC open with, or
        the next one if that has no data in the `time_ranges`.
    time_ranges : list of tuple of float, optional
        The (start, end) of the times to use, in the units of the light curve (BJD-2457000), without
        the end itself; by default all of them.
    data_dir : str
        Directory where the FITS file is located.

    Returns
    -------
    values : dict
        The geometric parameters by the names that they have in the EB model, None for those not found.
    provenance : str
        The provenance of the light curve.

    Raises
    ------
    FileNotFoundError
        If the FITS file does not exist.
    ValueError
        If the ephemeris is not complete, the file does not have the provenance, or it has too few points.
    """
    if ephemeris is None or not ephemeris.period or ephemeris.bjd0 is None:
        raise ValueError(f'TIC {tess_id:010d} has no ephemeris to fold the light curve with.')

    data = load_data(tess_id, provenance=provenance, data_dir=data_dir)
    for name in provenances.by_preference(data):
        times, fluxes, ferrs = (np.asarray(data[name][column], dtype=np.float64) for column in ('times', 'fluxes', 'ferrs'))
        usable = np.isfinite(times) & np.isfinite(fluxes)
        if time_ranges is not None:
            usable &= np.any([(times >= start) & (times < end) for start, end in time_ranges], axis=0)
        if usable.any():
            phases = bjd2phase(times[usable], ephemeris.bjd0, ephemeris.period)
            return geometry.fit_geometry(phases, fluxes[usable], ferrs[usable]), name
    raise ValueError(f'TIC {tess_id:010d} has no usable {provenance or "syndicated"} light curve' + (' from these times.' if time_ranges is not None else '.'))


def _folded(cycles, fluxes, nbins):
    """The mean of the fluxes in each of `nbins` bins in phase, and how many there are; empty bins are interpolated over."""
    bins = ((cycles % 1) * nbins).astype(np.intp) % nbins
    counts = np.bincount(bins, minlength=nbins)
    filled = np.flatnonzero(counts)
    means = np.bincount(bins, weights=fluxes, minlength=nbins)[filled] / counts[filled]
    return np.interp(np.arange(nbins), filled, means, period=nbins), counts


def _lines_up(times, fluxes, period, nbins):
    """How well the light curve lines up with itself at a period: the variance of its means in phase bins, times the number of points."""
    means, counts = _folded(times / period, fluxes, nbins)
    return np.sum(counts * means**2)


def _search_period(times, fluxes, period, nbins, tolerance):
    """
    The period within `tolerance` (relative) of `period` at which the light curve lines
    up the best. The times are relative to where the ephemeris that this starts from is.

    The more periods the light curve covers, the more finely the trial periods have to be
    spaced, so for short periods trying all of them on all points would take long. The
    search then starts with the points near time 0, and follows the best NBEST periods as
    it takes in points that are farther and farther away.
    """
    NBEST = 5  # periods to follow from one stage to the next
    AROUND = 40  # how many of the previous stage's steps to look around each of them
    WORK = 2e7  # points times trial periods to start with, which take some 0.3 s

    distances = np.sort(np.abs(times))
    trials = 16 * tolerance * nbins * distances / period  # at most, with the points up to each of the distances
    reach = distances[np.count_nonzero(trials * np.arange(1, len(times) + 1) < WORK) - 1]
    best, spread = [period], tolerance * period
    while True:
        used = np.abs(times) <= reach
        step = 0.25 * period**2 / nbins / np.ptp(times[used])  # moves the last point by a quarter of a bin
        around = np.arange(-np.ceil(spread / step), np.ceil(spread / step) + 1)
        steps = np.unique(np.concatenate([np.round((p - period) / step) + around for p in best]))
        trials = period + step * steps
        trials = trials[np.abs(trials / period - 1) <= tolerance]
        scores = [_lines_up(times[used], fluxes[used], trial, nbins) for trial in trials]

        best = []
        for i in np.argsort(scores)[::-1]:
            if all(abs(trials[i] - p) > 4 * step for p in best):  # not next to one that is there already
                best.append(trials[i])
                if len(best) == NBEST:
                    break
        if used.all():
            return best[0]
        spread = AROUND * step
        # twice as far, or up to the first points after a gap:
        reach = max(2 * reach, 1.02 * distances[np.searchsorted(distances, reach, side='right')])


def _fit_period(times, fluxes, period, nbins):
    """
    The period that lines the light curve up the best, from a least-squares fit, and its
    uncertainty. `period` has to be close already: a light curve with a period that is a
    little off drifts in phase, and the fit finds the drift against its mean shape.
    """
    times = times - np.mean(times)
    uncertainty = np.inf
    for _ in range(10):
        cycles = times / period
        shape, _ = _folded(cycles, fluxes, nbins)
        shape = (np.roll(shape, 1) + 2 * shape + np.roll(shape, -1)) / 4
        slope = (np.roll(shape, -1) - np.roll(shape, 1)) / 2 * nbins  # per cycle
        phases, centers = cycles % 1, (np.arange(nbins) + 0.5) / nbins
        residuals = fluxes - np.interp(phases, centers, shape, period=1)
        slopes = np.interp(phases, centers, slope, period=1)

        design = np.array([slopes, slopes * cycles])
        try:
            covariance = np.linalg.inv(design @ design.T)
        except np.linalg.LinAlgError:  # a constant light curve
            break
        drift = (covariance @ design @ residuals)[1]
        limit = 0.25 / nbins / np.ptp(cycles)
        period *= 1 - np.clip(drift, -limit, limit)
        uncertainty = period * np.std(residuals) * np.sqrt(covariance[1, 1])
        if abs(drift) * period < 0.05 * uncertainty:
            break
    return period, uncertainty


def _eclipse_center(cycles, fluxes, nbins):
    """
    The phase, from -0.5 to 0.5, of the middle of an eclipse: the one at phase 0, if there
    is one within 0.1 that is at least a third as deep as the deepest, otherwise the deepest.
    """
    nbins = min(nbins, 400)
    shape, _ = _folded(cycles, fluxes, nbins)
    shape = (np.roll(shape, 1) + shape + np.roll(shape, -1)) / 3
    depths = np.median(shape) - shape

    lowest = np.argmax(depths)
    nearby = np.arange(-(nbins // 10), nbins // 10 + 1)
    here = nearby[np.argmax(depths[nearby])]
    if here not in (nearby[0], nearby[-1]) and depths[here] > depths[lowest] / 3:
        lowest = here

    # halfway between ingress and egress, at several depths:
    middles = []
    for level in depths[lowest] * np.linspace(0.3, 0.7, 9):
        ends = []
        for direction in (-1, 1):
            offsets = direction * np.arange(nbins // 2)
            i = np.argmax(depths[(lowest + offsets) % nbins] < level)  # the first one that is out of the eclipse
            inside, outside = depths[(lowest + offsets[[i - 1, i]]) % nbins]
            ends.append(direction * (i - 1 + (inside - level) / (inside - outside)) if i else 0)
        middles.append(lowest + np.mean(ends))
    phase = (np.median(middles) + 0.5) / nbins
    return phase - np.round(phase)


def refine_ephemeris(times, fluxes, bjd0, period, tolerance=0.01):
    """
    Refines an ephemeris that is a little off: finds the period near `period` at which the
    eclipses line up the best, and the middle of the eclipse that is at phase 0.

    Parameters
    ----------
    times, fluxes : ndarray
        The light curve.
    bjd0, period : float
        The ephemeris to start from. If there is no eclipse at its phase 0, the new one has
        the deepest eclipse there.
    tolerance : float, optional
        How far from `period` to look, relative to it.

    Returns
    -------
    bjd0 : float
        If the one given is not at a time in the light curve, an eclipse that is, near it:
        far from the data, the uncertainty of the period adds up over the cycles.
    period : float
    uncertainty : float
        Of the period, for white noise.

    Raises
    ------
    ValueError
        If the light curve cannot tell the period, or if it is not in this range.
    """
    times, fluxes = np.asarray(times, dtype=np.float64), np.asarray(fluxes, dtype=np.float64)
    usable = np.isfinite(times) & np.isfinite(fluxes)
    times, fluxes = times[usable], fluxes[usable]
    if len(times) < 50 or np.ptp(times) < 2 * period:
        raise ValueError('there have to be at least two periods of data')

    # means of 10 minutes, or of 0.01 in phase if that is shorter, are as good, and faster:
    _, cells, counts = np.unique(np.floor(times / min(10 / 1440, period / 100)), return_inverse=True, return_counts=True)
    times, fluxes = np.bincount(cells, weights=times) / counts, np.bincount(cells, weights=fluxes) / counts

    # flares and other bright outliers would line up, too:
    median = np.median(fluxes)
    fluxes = np.minimum(fluxes, median + 5 * 1.4826 * np.median(np.abs(fluxes - median)))
    fluxes -= np.mean(fluxes)
    if not np.any(fluxes):
        raise ValueError('the light curve is constant')

    # start from the time in the data where the ephemeris is the closest to being right:
    start = bjd0 + np.round((times[np.argmin(np.abs(times - bjd0))] - bjd0) / period) * period
    nbins = int(np.clip(period / 0.03, 40, 1000))  # of 45 minutes, as eclipses take hours at any period
    best = _search_period(times - start, fluxes, period, nbins, tolerance)
    if abs(best / period - 1) > 0.99 * tolerance:
        raise ValueError(f'the best period is not within {tolerance:.0%} of this one')
    refined, uncertainty = _fit_period(times - start, fluxes, best, nbins)

    start += _eclipse_center((times - start) / refined, fluxes, nbins) * refined
    return float(start), float(refined), float(uncertainty)
