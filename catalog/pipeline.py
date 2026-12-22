import subprocess
import numpy as np
import tempfile
import os

from astropy.timeseries import BoxLeastSquares as BLS

from scipy.signal import find_peaks, peak_prominences



def read_from_path(tess_id, provenance, data_dir='static/catalog', normalize=True, remove_nans=True):
    times, fluxes, ferrs = provenance.lc(tess_id=tess_id, data_dir=data_dir, normalize=normalize, remove_nans=remove_nans)
    return times, fluxes, ferrs


def estimate_period(time, flux, window):
    """
    Estimate period of a light curve using the autocorrelation function.

    Parameters
    ----------
    time : ndarray
        Time array.
    flux : ndarray
        Flux array.
    window : float
        Window size for the template.

    Returns
    -------
    period : float
        Estimated period.
    """
    dtime = np.diff(time)
    gaps = np.where(dtime > 1.1 * np.min(dtime))[0]  # not used at present, but it should be used to remove gaps
    dflux = np.diff(flux)
    segment = time[:-1] < time[0] + window
    template = dflux[segment]
    acorr = np.correlate(dflux, template, mode='valid')
    peaks = find_peaks(acorr, height=0.0)
    prominences, _, _ = peak_prominences(acorr, peaks[0])
    peaks = find_peaks(acorr, height=0.0, prominence=np.mean(prominences))
    period = 2 * np.mean(np.diff(peaks[0])) * dtime[0]
    return period


def lombscargle(time, flux, freqs, LS_CHUNK=8192):
    """
    Lomb-Scargle power of a light curve at evenly spaced angular frequencies. It is
    the same as that of scipy.signal.lombscargle(normalize=False), which takes any
    frequencies, but some 40 to 80 times faster (for 1,000 to 20,000 points).

    The power at a frequency w follows from two sums over the points: of flux*exp(iwt)
    and of exp(2iwt). Evenly spaced frequencies can be written as w = u + v, with u from
    a coarse grid and v from the fine grid between two of its frequencies. Then exp(iwt)
    = exp(iut) exp(ivt), so the sums at all frequencies are a product of two matrices,
    and sines and cosines are only needed at the frequencies of the two grids: 245 of
    them, not 14,900, for the default grid of run_lombscargle().

    Parameters
    ----------
    time : ndarray
        Times, in any order.
    flux : ndarray
        Fluxes, with their mean subtracted.
    freqs : ndarray
        Angular frequencies, evenly spaced.
    LS_CHUNK : int, optional, default=8192
        Number of points to process at once, to limit memory consumption.

    Returns
    -------
    ndarray
        Power at each frequency.
    """
    time = np.asarray(time, dtype=np.float64)
    flux = np.asarray(flux, dtype=np.float64)
    time = time - np.mean(time)  # the power does not depend on it, and the rounding errors are smaller

    nfine = int(np.ceil(np.sqrt(len(freqs))))
    ncoarse = int(np.ceil(len(freqs) / nfine))
    step = (freqs[-1] - freqs[0]) / max(1, len(freqs) - 1)
    coarse = freqs[0] + step * nfine * np.arange(ncoarse)
    fine = step * np.arange(nfine)

    flux_sum = np.zeros((ncoarse, nfine), dtype=np.complex128)  # of flux*exp(iwt)
    double_sum = np.zeros((ncoarse, nfine), dtype=np.complex128)  # of exp(2iwt)
    for i in range(0, len(time), LS_CHUNK):
        chunk = time[i:i+LS_CHUNK]
        u = np.exp(1j * np.outer(coarse, chunk))
        v = np.exp(1j * np.outer(chunk, fine))
        flux_sum += (u * flux[i:i+LS_CHUNK]) @ v
        double_sum += (u * u) @ (v * v)
    # the last frequencies of the coarse grid can go beyond freqs:
    flux_sum = flux_sum.ravel()[:len(freqs)]
    double_sum = double_sum.ravel()[:len(freqs)]

    # shift the times by tau (Scargle 1982), so that the sine and the cosine are orthogonal:
    flux_sum = flux_sum * np.exp(-0.5j * np.angle(double_sum))
    cos2 = 0.5 * (len(time) + np.abs(double_sum))
    # evenly sampled times can have all sines 0; then so is their sum with the flux, and they add nothing:
    sin2 = np.maximum(len(time) - cos2, 1e-9 * len(time))
    return 0.5 * (flux_sum.real**2 / cos2 + flux_sum.imag**2 / sin2)


def run_lombscargle(data, pmin=0.1, pmax=15, pstep=0.001, npeaks=0, LS_CHUNK=8192):
    wmin = 2*np.pi/pmax
    wmax = 2*np.pi/pmin
    wstep = 2*np.pi*pstep/pmin/pmax

    w = np.arange(wmin, wmax, wstep)

    time = data['times']
    flux = (data['fluxes'] - np.mean(data['fluxes']))/np.std(data['fluxes'])
    power = lombscargle(time, flux, w, LS_CHUNK=LS_CHUNK)
    # logfap = np.log10(1.0 - exponweib.cdf(power, a=1.0, c=1.0, loc=0.0, scale=1.0))

    # Find peaks
    if npeaks > 0:
        peak_indices = (-power).argsort()[:npeaks]
        peak_freqs = w[peak_indices]
        peak_powers = power[peak_indices]
        peak_periods = 1.0/peak_freqs
    else:
        peak_freqs = []
        peak_powers = []
        peak_periods = []

    return {
        'freqs': w,
        'periods': 2*np.pi/w,
        'powers': power,
        'peak_frequencies': peak_freqs,
        'peak_powers': peak_powers,
        'peak_periods': peak_periods
    }


def run_vartools_lombscargle(time, flux, ferr, pmin=0.1, pmax=15, subsample=0.001, npeaks=3, extras=''):
    with tempfile.NamedTemporaryFile() as lcf:
        np.savetxt(lcf, np.vstack((time, flux, ferr)).T)

        cmdline = 'vartools -i %s -ascii -LS %f %f %f %d 1 /%s/ %s' % (lcf.name, pmin, pmax, subsample, npeaks, tempfile.gettempprefix(), extras)
        ls = subprocess.run(cmdline.split(), stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        lsres = ls.stdout.split()

        freq, ls, logfap = np.loadtxt('%s.ls' % lcf.name, unpack=True)
        os.unlink('%s.ls' % lcf.name)

        rv = {}
        rv['freq'] = freq
        rv['ls'] = ls
        rv['logfap'] = logfap
        rv['periods'] = [float(lsres[1+4*i+0]) for i in range(npeaks)]
        rv['logfaps'] = [float(lsres[1+4*i+1]) for i in range(npeaks)]
        rv['persnrs'] = [float(lsres[1+4*i+2]) for i in range(npeaks)]
        rv['lsstats'] = [float(lsres[1+4*i+3]) for i in range(npeaks)]

    return rv


def run_bls(time, flux, ferr, pmin=0.1, duration=0.05):
    # some provenances provide no (or NaN) uncertainties; BLS then weighs all points equally:
    if ferr is not None and not np.all(np.isfinite(ferr)):
        ferr = None
    bls = BLS(t=time, y=flux, dy=ferr)
    periodogram = bls.autopower(duration, minimum_n_transit=2, minimum_period=pmin, maximum_period=(time[-1]-time[0])/2)
    max_power = np.argmax(periodogram.power)
    stats = bls.compute_stats(periodogram.period[max_power], periodogram.duration[max_power], periodogram.transit_time[max_power])
    return periodogram, stats
