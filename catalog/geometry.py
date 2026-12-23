"""
Geometric models of phased light curves: where the eclipses are, and how wide and deep.

fit_polyfit() fits a chain of parabolas (Prsa et al. 2008, ApJ 687, 542), as the original code does
(https://github.com/aprsa/polyfit, in C). fit_twogaussian() fits the two-Gaussian models of Mowlavi
et al. (2017, A&A 606, A92) by the rules that Gaia's catalogs of eclipsing binaries are made with
(Mowlavi et al. 2023, A&A 674, A16; Gaia DR4 documentation, Sect. 15.9).
"""

import numpy as np

# a parabola as wide as this is a fit to the variation outside the eclipses:
MAX_WIDTH = 0.41

# The rules for the two-Gaussian models. Those of Gaia's catalogs: the width of an eclipse in standard
# deviations of its Gaussian, and the largest one; how far apart two eclipses have to be; and how much
# lower than the highest the BIC of a model can be to count as equally good, in which case the model
# that comes first in this list is picked:
WIDTH_IN_SIGMAS = 5.6
MAX_DURATION = 0.4
MIN_SEPARATION = 0.08
EQUALLY_GOOD = 30
RANKING = ('CG12', 'CG12E1', 'CG12E2', 'CG', 'CGE', 'CE', 'C')
# And those for what counts as an eclipse here: the smallest ratio of its depth to the noise of the points
# in its middle, and how many times wider than the other eclipse it can be:
MIN_SNR = 5
MAX_WIDTH_RATIO = 4

ECLIPSE_KEYS = ('prim_width', 'sec_width', 'prim_depth', 'sec_depth', 'prim_pos', 'sec_pos')


def prepare(phases, fluxes, ferrs=None):
    """
    The phases (wrapped to [-0.5, 0.5)), fluxes and uncertainties of the usable points, in order of
    phase. Without uncertainties, or if any of them is not usable, all points get the same one,
    estimated from the scatter between neighbors.
    """
    phases, fluxes = np.asarray(phases, dtype=np.float64), np.asarray(fluxes, dtype=np.float64)
    usable = np.isfinite(phases) & np.isfinite(fluxes)
    phases, fluxes = phases[usable], fluxes[usable]
    phases = phases - np.floor(phases + 0.5)
    order = np.argsort(phases, kind='stable')
    phases, fluxes = phases[order], fluxes[order]
    if ferrs is not None:
        ferrs = np.asarray(ferrs, dtype=np.float64)[usable][order]
    if ferrs is None or not np.all(np.isfinite(ferrs) & (ferrs > 0)):
        scatter = 1.4826 / np.sqrt(2) * np.median(np.abs(np.diff(fluxes))) if len(fluxes) > 1 else 0
        ferrs = np.full(len(phases), scatter or 1e-3)
    return phases, fluxes, ferrs


# ---------------------------------------- polyfit ----------------------------------------

class ParabolaChain:
    """
    A chain of parabolas between knots, continuous and periodic in phase, for a light curve.

    The first parabola is fit to its points, each of the others too, but starting from the end of
    the one before, and the last one also has to end where the first one starts. A weighted fit of a
    parabola only needs a few sums over its points (of w, wx, ... wx^4, wy, wyx, wyx^2 and wy^2),
    and between any two knots these are differences of cumulative sums over all points. So with the
    cumulative sums computed once, fitting a chain takes the same few operations whether there are a
    thousand points or a million, and many chains can be fitted at once.
    """

    # stretches narrower than this are measured from a nearby origin (see __init__):
    NARROW = 1 / 64

    def __init__(self, phases, fluxes, ferrs):
        self.phases = phases
        self.nobs = len(phases)
        self.shift = float(np.average(fluxes, weights=ferrs**-2.0))
        # the points twice, as the last parabola wraps around:
        x = np.concatenate((phases, phases + 1)).astype(np.longdouble)
        w = np.tile(ferrs, 2).astype(np.longdouble)**-2
        wy = w * np.tile(fluxes - self.shift, 2)
        wyy = wy * np.tile(fluxes - self.shift, 2)

        # The sums over a narrow stretch are small differences of large sums. That costs digits, which
        # is why they are longdoubles, and why there are three sets of sums: with all phases measured
        # from 0, and with phases measured from the middle of the cell they are in, for two sets of
        # cells that are offset by half a cell, so that any narrow stretch is within a cell of one set:
        self.sums = np.zeros((3, 2 * self.nobs + 1, 9), dtype=np.longdouble)
        for sums, origin in zip(self.sums, (0, self._middle(x, 0), self._middle(x, 0.5))):
            dx = x - origin
            terms = [w, w * dx]
            terms += [terms[1] * dx]
            terms += [terms[2] * dx]
            terms += [terms[3] * dx, wy, wy * dx]
            terms += [terms[6] * dx, wyy]
            for i, term in enumerate(terms):
                np.cumsum(term, out=sums[1:, i])

    def _middle(self, x, offset):
        """The middle of the cell that the phase `x` is in; the cells are two NARROW wide."""
        size = 2 * self.NARROW
        return (np.floor(x / size + offset) + 0.5 - offset) * size

    def fit(self, knots):
        """
        Fits a chain for each row of `knots` (in ascending order, in [-0.5, 0.5]).

        Returns the chi2 of each, and the coefficients (a, b, c) of its parabolas,
        a*(x-knot)^2 + b*(x-knot) + c. The chi2 is infinite if a parabola has fewer than 3 points.
        """
        knots = np.atleast_2d(np.asarray(knots, dtype=np.float64))
        nchains, nknots = knots.shape
        first = np.searchsorted(self.phases, knots, side='left')
        first = np.concatenate((first, first[:, :1] + self.nobs), axis=1)
        width = np.diff(np.concatenate((knots, knots[:, :1] + 1), axis=1), axis=1)
        good = np.all(np.diff(first, axis=1) > 2, axis=1) & np.all(width > 0, axis=1)

        # which of the three sets of sums to use, and where it measures the phases from:
        which = np.zeros(knots.shape, dtype=int)
        origin = np.zeros(knots.shape)
        for i, offset in ((1, 0), (2, 0.5)):
            middle = self._middle(knots, offset)
            within = (width < self.NARROW) & (knots + width < middle + self.NARROW)
            which[within], origin[within] = i, middle[within]
        s = np.moveaxis(self.sums[which, first[:, 1:]] - self.sums[which, first[:, :-1]], 2, 0)

        # the sums with the phases measured from the knot, in units of the distance to the next one:
        k = origin - knots.astype(np.longdouble)
        k2, k3, k4 = k**2, k**3, k**4
        h = np.where(width > 0, width, 1)
        w0 = s[0].astype(np.float64)
        w1 = ((s[1] + k*s[0]) / h).astype(np.float64)
        w2 = ((s[2] + 2*k*s[1] + k2*s[0]) / h**2).astype(np.float64)
        w3 = ((s[3] + 3*k*s[2] + 3*k2*s[1] + k3*s[0]) / h**3).astype(np.float64)
        w4 = ((s[4] + 4*k*s[3] + 6*k2*s[2] + 4*k3*s[1] + k4*s[0]) / h**4).astype(np.float64)
        y0 = s[5].astype(np.float64)
        y1 = ((s[6] + k*s[5]) / h).astype(np.float64)
        y2 = ((s[7] + 2*k*s[6] + k2*s[5]) / h**2).astype(np.float64)
        yy = s[8].astype(np.float64)

        a, b, c = np.zeros((3, nchains, nknots))
        chi2 = np.zeros(nchains)
        with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
            for j in range(nknots):
                if j == 0:  # all three coefficients are free; c drops out by subtracting the means:
                    m1, m2, my = w1[:, 0] / w0[:, 0], w2[:, 0] / w0[:, 0], y0[:, 0] / w0[:, 0]
                    s22, s12, s11 = w4[:, 0] - m2*w2[:, 0], w3[:, 0] - m2*w1[:, 0], w2[:, 0] - m1*w1[:, 0]
                    t2, t1, tt = y2[:, 0] - m2*y0[:, 0], y1[:, 0] - m1*y0[:, 0], yy[:, 0] - my*y0[:, 0]
                else:  # continues the previous one:
                    c[:, j] = a[:, j-1] + b[:, j-1] + c[:, j-1]
                    cj = c[:, j]
                    s22, s12, s11 = w4[:, j], w3[:, j], w2[:, j]
                    t2, t1 = y2[:, j] - cj*w2[:, j], y1[:, j] - cj*w1[:, j]
                    tt = yy[:, j] - 2*cj*y0[:, j] + cj**2*w0[:, j]
                if j < nknots - 1:
                    det = s22*s11 - s12**2
                    a[:, j] = (t2*s11 - t1*s12) / det
                    b[:, j] = (t1*s22 - t2*s12) / det
                    chi2 += tt - a[:, j]*t2 - b[:, j]*t1
                    if j == 0:
                        c[:, 0] = my - a[:, 0]*m2 - b[:, 0]*m1
                else:  # ends where the first one starts, which leaves a*(x^2 - x):
                    slope = c[:, 0] - cj
                    tg = t2 - t1 - slope*(s12 - s11)
                    a[:, j] = tg / (s22 - 2*s12 + s11)
                    b[:, j] = slope - a[:, j]
                    chi2 += tt - 2*slope*t1 + slope**2*s11 - a[:, j]*tg
        chi2[~good | ~np.isfinite(chi2)] = np.inf
        return chi2, np.stack((a / h**2, b / h, c + self.shift), axis=2)


def search_knots(chain, knots, step, iters=10000, seed=1):
    """
    Looks for better knots the way polyfit does: `iters` times, moves all knots at random by up to
    `step`, and keeps them if the chi2 is lower. Returns the knots and their chi2.

    Moves that do not help do not change what comes next, so many are tried at once, and only the
    ones after the first that helps have to be tried again. With the same `seed` this makes the
    same moves as polyfit (whose random numbers come from the same generator).
    """
    knots = np.sort(np.asarray(knots, dtype=np.float64))
    chi2 = chain.fit(knots)[0][0]
    random = np.random.RandomState(seed).bytes(4 * iters * len(knots))
    moves = np.frombuffer(random, dtype='<u4').reshape(iters, len(knots)) / 2.0**32
    i, size = 0, 32
    while i < iters:
        tests = knots + step * 2 * moves[i:i+size] - step
        tests[tests < -0.5] += 1
        tests[tests > 0.5] -= 1
        tests.sort(axis=1)
        values = chain.fit(tests)[0]
        better = np.flatnonzero(values < chi2)
        if len(better):
            knots, chi2 = tests[better[0]], values[better[0]]
            i += better[0] + 1
            size = 32
        else:
            i += len(tests)
            size = min(2 * size, 1024)
    return knots, chi2


def polyfit(phases, knots, coeffs):
    """The fluxes of a chain of parabolas, with the `knots` and `coeffs` that fit_polyfit() returns."""
    phases = np.asarray(phases, dtype=np.float64)
    phases = knots[0] + (phases - knots[0]) % 1
    i = np.searchsorted(knots, phases, side='right') - 1
    a, b, c = np.asarray(coeffs)[i].T
    dx = phases - np.asarray(knots)[i]
    return (a * dx + b) * dx + c


def fit_polyfit(phases, fluxes, ferrs=None, eclipses=None):
    """
    Fits a chain of four parabolas (Prsa et al. 2008) to a light curve.

    Parameters
    ----------
    phases, fluxes, ferrs : array-like
        The light curve; see prepare().
    eclipses : list of tuple, optional
        The (mu, sigma) of two Gaussian eclipses to start from; fit_twogaussian() finds them if not
        given ('starts' of what it returns).

    Returns
    -------
    dict
        'knots', 'coeffs' (see polyfit()) and 'chi2' of the chain; and 'eclipses', the widths, depths
        and phases of the eclipses (see ECLIPSE_KEYS), nan for those that it does not have.

    Notes
    -----
    For the same knots, this is the fit of polyfit 2020-05-07 (the C program), and search_knots()
    looks for better ones in the same way. What it starts from is different: polyfit's own search
    needs runs of points below the mean flux, which a few noisy points break. Instead, the knots start
    at the edges of the Gaussian eclipses, and, in case these are wrong, at polyfit's defaults. The
    moves also get smaller towards the end.
    """
    phases, fluxes, ferrs = prepare(phases, fluxes, ferrs)
    if len(phases) < 12:
        raise ValueError('the light curve has too few points for a polyfit.')
    if eclipses is None:
        eclipses = fit_twogaussian(phases, fluxes, ferrs)['starts']
    chain = ParabolaChain(phases, fluxes, ferrs)

    starts = [np.array([-0.4, -0.1, 0.1, 0.4])]
    for size in (1.4, 1.9):  # where a parabola through a Gaussian ends, in its sigmas, for a shallow and a deep one
        edges = np.ravel([(mu - size * sigma, mu + size * sigma) for mu, sigma in eclipses])
        starts.append(np.sort(edges - np.round(edges)))
    best = None
    for knots in starts:
        for shrink, iters in ((1, 2000), (4, 500), (16, 500), (64, 500)):
            step = np.diff(np.append(knots, knots[0] + 1)).min() / 5
            knots, chi2 = search_knots(chain, knots, step / shrink, iters)
        if best is None or chi2 < best[1]:
            best = knots, chi2
    knots, chi2 = best
    if not np.isfinite(chi2):
        raise ValueError('the light curve has too few points between the knots for a polyfit.')
    coeffs = chain.fit(knots)[1][0]

    # The eclipses are the two deepest minima of the chain. Each is a parabola with its minimum between
    # its knots, or a knot at the bottom of a V-shaped eclipse, which ligeor misses. For these, the
    # narrower side counts for both halves, as the other one can be the maximum of a contact binary:
    widths = np.diff(np.append(knots, knots[0] + 1))
    a, b, c = coeffs.T
    ends = c + b * widths + a * widths**2
    slopes = b + 2 * a * widths  # at the ends
    minima = []
    for i in range(len(knots)):
        if b[i] < 0 < slopes[i]:
            minima.append((c[i] - b[i]**2 / (4*a[i]), widths[i], knots[i] - b[i] / (2*a[i]), [c[i], ends[i]]))
        if slopes[i-1] < 0 < b[i]:
            half = min(widths[i-1], widths[i])
            minima.append((c[i], 2 * half, knots[i], list(polyfit([knots[i] - half, knots[i] + half], knots, coeffs))))
    minima = sorted(minima)[:2]
    outside = np.mean([minimum[3] for minimum in minima]) if minima else np.nan
    eclipses = [(width, outside - flux, phase) for flux, width, phase, _ in minima]
    return {
        'knots': knots,
        'coeffs': coeffs,
        'chi2': chi2,
        'eclipses': _as_dict(_credible(eclipses, np.std(fluxes - polyfit(phases, knots, coeffs)))),
    }


# ---------------------------------- two-Gaussian models ----------------------------------

# The models: a constant minus up to two Gaussians (the eclipses) and half a cosine with two periods per
# orbit (the ellipsoidal variation), with its minima at the first (E, E1) or second (E2) eclipse, if any:
TWOGAUSSIAN_PARAMS = {
    'C': ('C',),
    'CE': ('C', 'Aell', 'phi0'),
    'CG': ('C', 'mu1', 'd1', 'sigma1'),
    'CGE': ('C', 'mu1', 'd1', 'sigma1', 'Aell'),
    'CG12': ('C', 'mu1', 'd1', 'sigma1', 'mu2', 'd2', 'sigma2'),
    'CG12E1': ('C', 'mu1', 'd1', 'sigma1', 'mu2', 'd2', 'sigma2', 'Aell'),
    'CG12E2': ('C', 'mu1', 'd1', 'sigma1', 'mu2', 'd2', 'sigma2', 'Aell'),
}


PHASES = ('mu1', 'mu2', 'phi0')  # the parameters that wrap around


def _gaussian(phases, mu, sigma):
    """A periodic Gaussian, and its derivatives with respect to `mu` and `sigma`."""
    dx = phases - mu
    dx -= np.round(dx)
    value, dmu, dsigma = 0, 0, 0
    for i in range(-2, 3) if sigma > 0.07 else (0,):  # the copies one or two periods away
        z = (dx - i) / sigma
        g = np.exp(-0.5 * z * z)
        gz = g * z
        value, dmu, dsigma = value + g, dmu + gz, dsigma + gz * z
    return value, dmu / sigma, dsigma / sigma


def _evaluate(phases, func, params):
    """The fluxes of the two-Gaussian model `func`, and their derivatives, one row per parameter."""
    names = TWOGAUSSIAN_PARAMS[func]
    derivs = np.empty((len(names), len(phases)))
    derivs[0] = 1
    fluxes = np.full(len(phases), params[0])
    for i in (1, 4):
        if len(names) > i + 2 and names[i].startswith('mu'):
            mu, d, sigma = params[i:i+3]
            g, dmu, dsigma = _gaussian(phases, mu, sigma)
            fluxes -= d * g
            derivs[i], derivs[i+1], derivs[i+2] = -d * dmu, -g, -d * dsigma
    if 'Aell' in names:
        i = names.index('Aell')
        center = {'CGE': 1, 'CG12E1': 1, 'CG12E2': 4}.get(func, i + 1)  # which parameter is the phase of its minima
        angle = 4 * np.pi * (phases - params[center])
        derivs[i] = -0.5 * np.cos(angle)
        fluxes += params[i] * derivs[i]
        slope = -2 * np.pi * params[i] * np.sin(angle)
        if center == i + 1:
            derivs[center] = slope
        else:
            derivs[center] += slope
    return fluxes, derivs


def twogaussian(phases, func, params):
    """The fluxes of the two-Gaussian model `func` with parameters `params` (see TWOGAUSSIAN_PARAMS)."""
    return _evaluate(np.asarray(phases, dtype=np.float64), func, params)[0]


def _bounds(func, fluxes):
    """
    The lower and upper bounds of the parameters. The constant has none: for a contact binary, it is
    above all points, as the Gaussians overlap. A Gaussian can also be deeper than the points in it.
    """
    largest = 100 * (fluxes.max() - fluxes.min())
    bounds = {'d': (0, largest), 's': (1e-5, 0.5), 'A': (0, largest)}
    return np.array([bounds.get(name[0], (-np.inf, np.inf)) for name in TWOGAUSSIAN_PARAMS[func]], dtype=float).T


def _minimize(phases, fluxes, weights, func, params, bounds, tolerance=1e-9, iters=50):
    """
    Least-squares fit of a two-Gaussian model from the parameters `params` on, within bounds
    (Levenberg-Marquardt, leaving out the parameters that push against a bound), until a step lowers
    the chi2 by less than a fraction `tolerance`. Returns the parameters and the chi2.
    """
    root = np.sqrt(weights)
    lower, upper = bounds
    names = TWOGAUSSIAN_PARAMS[func]
    largest = np.where(np.isin(names, PHASES), 0.1, np.inf)  # the largest step

    def evaluate(params):
        model, derivs = _evaluate(phases, func, params)
        resid = root * (fluxes - model)
        return resid @ resid, resid, derivs

    params = np.clip(params, lower, upper)
    chi2, resid, derivs = evaluate(params)
    damping = 1e-3
    for _ in range(iters):
        derivs *= root
        curvature, gradient = derivs @ derivs.T, derivs @ resid
        scale = np.diag(curvature)
        free = np.flatnonzero(~((params <= lower) & (gradient <= 0) | (params >= upper) & (gradient >= 0)) & (scale > 0))
        if not len(free):
            break
        hessian, gradient, scale = curvature[free][:, free], gradient[free], scale[free]
        gain = 0
        while damping < 1e8:
            hessian[np.arange(len(free)), np.arange(len(free))] = scale * (1 + damping)
            test = params.copy()
            try:
                test[free] += np.clip(np.linalg.solve(hessian, gradient), -largest[free], largest[free])
            except np.linalg.LinAlgError:
                damping *= 10
                continue
            test = np.clip(test, lower, upper)
            test_chi2, test_resid, test_derivs = evaluate(test)
            if test_chi2 < chi2:
                gain = chi2 - test_chi2
                params, chi2, resid, derivs = test, test_chi2, test_resid, test_derivs
                damping = max(damping / 10, 1e-9)
                break
            damping *= 8
        if gain <= 1e-4 + tolerance * chi2:
            break
    return params, chi2


def _complete(phases, fluxes, weights, func, eclipses, bounds):
    """
    The parameters of a two-Gaussian model with the phases and widths of its eclipses given: for the
    others it is a linear fit. `eclipses` are (mu, sigma).
    """
    params = [1.0]
    for mu, sigma in eclipses:
        params += [mu, 1.0, sigma]
    linear = [0, *(2 + 3*i for i in range(len(eclipses)))]
    if 'Aell' in TWOGAUSSIAN_PARAMS[func]:
        linear.append(len(params))
        params += [1.0]
    if 'phi0' in TWOGAUSSIAN_PARAMS[func]:
        params += [0.0]
    columns = _evaluate(phases, func, np.array(params))[1][linear]
    if 'phi0' in TWOGAUSSIAN_PARAMS[func]:
        columns = np.vstack((columns, -0.5 * np.sin(4 * np.pi * phases)))
    values = np.linalg.lstsq((columns * np.sqrt(weights)).T, fluxes * np.sqrt(weights), rcond=None)[0]
    if 'phi0' in TWOGAUSSIAN_PARAMS[func]:
        params[-1] = np.arctan2(values[-1], values[-2]) / (4 * np.pi)
        values = np.append(values[:-2], np.hypot(values[-1], values[-2]))
    params = np.array(params)
    params[linear] = values
    return np.clip(params, *bounds)


def _bin(phases, fluxes, weights, nbins):
    """Weighted mean phases and fluxes in `nbins` equal bins, with the weights and numbers of the points in them."""
    index = np.minimum(((phases + 0.5) * nbins).astype(int), nbins - 1)
    total = np.bincount(index, weights, nbins)
    with np.errstate(invalid='ignore'):
        means = [np.bincount(index, weights * values, nbins) / total for values in (phases, fluxes)]
    return means[0], means[1], total, np.bincount(index, minlength=nbins)


class _EclipseFinder:
    """
    Finds where a Gaussian eclipse improves a fit the most, for all phases and a range of widths at
    once: for one width that takes a few convolutions with the Gaussian, so a few Fourier transforms.
    """

    NBINS = 1024
    SIGMAS = np.geomspace(0.001, 0.12, 15)
    _offsets = np.fft.fftfreq(NBINS)  # phases from 0, wrapped
    KERNELS = np.exp(-0.5 * (_offsets / SIGMAS[:, None])**2)
    WINDOWS = (np.abs(_offsets) <= 0.5 * WIDTH_IN_SIGMAS * SIGMAS[:, None]).astype(float)
    TRANSFORMS = np.fft.rfft(KERNELS), np.fft.rfft(KERNELS**2), np.fft.rfft(WINDOWS)

    def __init__(self, phases, fluxes, weights, ellipsoidal=False):
        self.phases = (np.arange(self.NBINS) + 0.5) / self.NBINS - 0.5
        _, fluxes, self.weights, self.counts = _bin(phases, fluxes, weights, self.NBINS)
        self.resid = np.where(self.counts > 0, fluxes, 0)
        self.basis = []
        self._add(np.ones(self.NBINS))
        if ellipsoidal:
            self._add(np.cos(4 * np.pi * self.phases))
            self._add(np.sin(4 * np.pi * self.phases))

    def _add(self, column):
        """Fits a column too: makes it orthogonal to the others, and takes it out of the residuals."""
        for other in self.basis:
            column = column - (self.weights * other @ column) * other
        norm = np.sqrt(self.weights * column @ column)
        if norm > 0:
            column = column / norm
            self.basis.append(column)
            self.resid = self.resid - (self.weights * column @ self.resid) * column

    def _convolve(self, values, which=0):
        return np.fft.irfft(np.fft.rfft(values) * self.TRANSFORMS[which], self.NBINS)

    def next(self, others=()):
        """The (mu, sigma) of the next eclipse, apart from the `others`; None if there is none."""
        overlap = self._convolve(self.weights * self.resid)
        norm = self._convolve(self.weights, 1) - sum(self._convolve(self.weights * column)**2 for column in self.basis)
        enough = (self._convolve(self.counts, 2) > 2.5) & (norm > 1e-3 * self._convolve(self.weights, 1))
        for mu, sigma in others:
            if WIDTH_IN_SIGMAS * sigma > MAX_WIDTH:  # not an eclipse, so there can be one on top of it
                continue
            distance = np.abs(self.phases - mu - np.round(self.phases - mu))
            enough &= distance > 0.5 * WIDTH_IN_SIGMAS * (sigma + self.SIGMAS[:, None])
        gain = np.where(enough & (overlap < 0), overlap**2 / np.where(enough, norm, 1), 0)
        i, j = np.unravel_index(np.argmax(gain), gain.shape)
        if gain[i, j] == 0:
            return None
        self._add(np.roll(self.KERNELS[i], j))
        return self.phases[j], self.SIGMAS[i]


def _gaussians_of(func, params):
    """The (mu, d, sigma) of the Gaussians of the two-Gaussian model `func`."""
    return [tuple(params[i:i+3]) for i, name in enumerate(TWOGAUSSIAN_PARAMS[func]) if name.startswith('mu')]


def _is_valid(func, params, phases):
    """
    Whether the Gaussians of a model can be eclipses, by the rules of Gaia's catalogs: each has at least
    three points in it; they are not wider than an eclipse if there is only one, or if there is an
    ellipsoidal variation too, as they can then be a fit to that; and two are not on top of each other,
    unless one is too wide for an eclipse (which Gaia's rules do not allow, but variable stars need).
    """
    gaussians = _gaussians_of(func, params)
    widths = [WIDTH_IN_SIGMAS * sigma for _, _, sigma in gaussians]
    for (mu, _, _), width in zip(gaussians, widths):
        dx = phases - mu
        if np.count_nonzero(np.abs(dx - np.round(dx)) < 0.5 * width) < 3:
            return False
        if width > MAX_DURATION and (len(gaussians) == 1 or 'Aell' in TWOGAUSSIAN_PARAMS[func]):
            return False
    if len(gaussians) == 2 and max(widths) < max(MAX_DURATION, MAX_WIDTH_RATIO * min(widths)):
        distance = _minimum(func, params, gaussians[0]) - _minimum(func, params, gaussians[1])
        return abs(distance - np.round(distance)) >= MIN_SEPARATION
    return True


def _minimum(func, params, gaussian):
    """The phase of the minimum of a model next to one of its Gaussians: downhill from the middle of it."""
    shifts = [i for i, name in enumerate(TWOGAUSSIAN_PARAMS[func]) if name in PHASES]

    def slopes(phases):  # moving along the model is like moving everything in it the other way
        return -_evaluate(phases, func, params)[1][shifts].sum(axis=0)

    center, _, sigma = gaussian
    downhill = -np.sign(slopes(np.array([center]))[0])
    if downhill == 0:
        return center
    steps = np.append(0, np.geomspace(1e-3 * sigma, 0.5, 60))
    for _ in range(4):  # the stretch where the slope changes sign, in ever smaller steps:
        uphill = slopes(center + downhill * steps) * downhill >= 0
        uphill[0] = False
        if not uphill.any():
            return center
        last = np.argmax(uphill)
        steps = np.linspace(steps[last-1], steps[last], 60)
    return center + downhill * steps[-1]


def _eclipses(phases, fluxes, func, params):
    """
    The (width, depth, phase) of the eclipses of a two-Gaussian model, the deepest one first. As in Gaia's
    catalogs, the phase is that of the minimum next to the Gaussian, and the depth is measured there,
    from the brightest level of the model. Leaves out those that are a fit to the noise, or to variation
    outside the eclipses, if they are much wider than the other one.
    """
    level = twogaussian(np.linspace(0, 1, 1000, endpoint=False), func, params).max()
    resid = fluxes - twogaussian(phases, func, params)
    noise = 1.4826 * np.median(np.abs(resid - np.median(resid)))
    eclipses = []
    for mu, d, sigma in _gaussians_of(func, params):
        phase = _minimum(func, params, (mu, d, sigma))
        depth = level - twogaussian([phase], func, params)[0]
        npoints = np.count_nonzero(np.abs(phases - mu - np.round(phases - mu)) < sigma)
        if depth > 0 and depth * np.sqrt(npoints) >= MIN_SNR * noise:
            eclipses.append((WIDTH_IN_SIGMAS * sigma, depth, phase))
    eclipses.sort(key=lambda eclipse: -eclipse[1])
    if len(eclipses) == 2:
        wide, narrow = (0, 1) if eclipses[0][0] > eclipses[1][0] else (1, 0)
        if eclipses[wide][0] > MAX_WIDTH_RATIO * eclipses[narrow][0] and (wide == 1 or eclipses[wide][0] > MAX_DURATION):
            del eclipses[wide]
    return [(min(width, MAX_DURATION), depth, phase) for width, depth, phase in eclipses]


def fit_twogaussian(phases, fluxes, ferrs=None):
    """
    Fits the two-Gaussian models of Mowlavi et al. (2017) to a light curve and picks the best one.

    Parameters
    ----------
    phases, fluxes, ferrs : array-like
        The light curve; see prepare().

    Returns
    -------
    dict
        'func' and 'params', the model picked and its parameters (see TWOGAUSSIAN_PARAMS);
        'fits', the parameters, chi2 and BIC of each model, and whether it is 'valid' (only then can
        it be picked; see _is_valid()); 'starts', the (mu, sigma) of two Gaussians to start a polyfit
        from; and 'eclipses', the widths, depths and phases of the eclipses (see ECLIPSE_KEYS), nan
        for those that the model does not have.

    Notes
    -----
    The models, the rules to pick one and the definitions of the widths, depths and phases are those of
    Gaia's catalogs, but for fluxes instead of magnitudes. ligeor (https://github.com/gecheline/ligeor)
    fits the same models with other rules, which leave out the eclipses of contact binaries.

    It is faster than ligeor because the derivatives are calculated, not estimated from more models;
    because the light curve is not repeated over two periods, as the models are periodic; and because
    most of the work is done on a light curve of 2,048 bins, before a few last steps on all points. It
    also starts from the best eclipses among all phases and many widths, besides ligeor's guess: the
    lowest point, which can be an outlier.

    The models have no variation with one period per orbit (spots, reflection). If one of the Gaussians
    is used for that, there can be an eclipse that no Gaussian is left for. So if a model has two Gaussians
    but only one eclipse, it looks for another one in the residuals, and fits both if there is one.
    """
    phases, fluxes, ferrs = prepare(phases, fluxes, ferrs)
    if len(phases) < 10:
        raise ValueError('the light curve has too few points for a two-Gaussian model.')
    weights = ferrs**-2.0
    points = binned = (phases, fluxes, weights)
    if len(phases) > 4096:
        *means, counts = _bin(phases, fluxes, weights, 2048)
        binned = tuple(values[counts > 0] for values in means)

    # Where the eclipses can be, as pairs of (mu, sigma): the best ones without and with an ellipsoidal
    # variation, ligeor's guess (the lowest point, and the lowest one away from it), and an eclipse in
    # the middle of a broad dip:
    guesses = {}
    for ellipsoidal in (False, True):
        finder = _EclipseFinder(*points, ellipsoidal)
        first = finder.next()
        if first:
            guesses[ellipsoidal] = [first, finder.next([first]) or (first[0] + 0.5, first[1])]
    x, y, _ = binned
    lowest = x[np.argmin(y)]
    away = np.abs(x - lowest - np.round(x - lowest)) > 0.1
    guesses['lowest'] = [(lowest, 0.005), (x[away][np.argmin(y[away])] if away.any() else lowest + 0.5, 0.005)]
    center, sigma = guesses.get(False, guesses['lowest'])[0]
    guesses['broad'] = [(center, min(sigma, 0.02)), (center, 0.2)]

    fits = {}
    for func, names in TWOGAUSSIAN_PARAMS.items():
        bounds = _bounds(func, fluxes)
        neclipses = sum(name.startswith('mu') for name in names)
        if 'Aell' in names and neclipses:  # from the same model without the variation, and with its own eclipses:
            simpler = 'CG12' if neclipses == 2 else 'CG'
            starts = [[(mu, sigma) for mu, _, sigma in _gaussians_of(simpler, fits[simpler]['params'])], guesses.get(True), guesses.get(False)]
        else:
            starts = [guesses.get(False), guesses['lowest'], guesses['broad']]
        results = []
        for eclipses in starts:
            if eclipses is not None or not neclipses:
                params = _complete(*binned, func, (eclipses or [])[:neclipses], bounds)
                results.append(_minimize(*binned, func, params, bounds, tolerance=1e-6))
        valid = [result for result in results if _is_valid(func, result[0], phases)]
        params = min(valid or results, key=lambda result: result[1])[0]
        params, chi2 = _minimize(*points, func, params, bounds, tolerance=1e-6)
        params = np.where(np.isin(names, PHASES), params - np.round(params), params)  # to [-0.5, 0.5]
        fits[func] = {
            'params': params,
            'chi2': chi2,
            'bic': -np.sum(np.log(2 * np.pi * ferrs**2)) - chi2 - len(names) * np.log(len(phases)),
            'valid': _is_valid(func, params, phases),
        }

    # The constant model is always valid, but only picked if none of the others is as good:
    valid = [func for func in RANKING if fits[func]['valid']]
    highest = max(fits[func]['bic'] for func in valid)
    func = next(func for func in valid if fits[func]['bic'] >= highest - EQUALLY_GOOD)
    params, _ = _minimize(*points, func, fits[func]['params'], _bounds(func, fluxes))
    eclipses = _eclipses(phases, fluxes, func, params)

    if len(eclipses) == 1 and len(_gaussians_of(func, params)) == 2:
        width, _, phase = eclipses[0]
        first = phase, width / WIDTH_IN_SIGMAS
        resid = fluxes - twogaussian(phases, func, params)
        second = _EclipseFinder(phases, resid, weights).next([first])
        if second and WIDTH_IN_SIGMAS * second[1] < MAX_DURATION:
            lower, upper = bounds = _bounds('CG12', fluxes)
            upper[[3, 6]] = MAX_DURATION / WIDTH_IN_SIGMAS
            narrow, _ = _minimize(*points, 'CG12', _complete(*binned, 'CG12', [first, second], bounds), bounds)
            found = _eclipses(phases, fluxes, 'CG12', narrow)
            if len(found) == 2 and np.all(narrow[[3, 6]] < upper[[3, 6]]) and _is_valid('CG12', narrow, phases):
                func, params, eclipses = 'CG12', narrow, found

    return {
        'func': func,
        'params': params,
        'fits': fits,
        'starts': [(mu, sigma) for mu, _, sigma in _gaussians_of('CG12', fits['CG12']['params'])],
        'eclipses': _as_dict(eclipses),
    }


def _credible(eclipses, scatter):
    """
    The (width, depth, phase) of the eclipses of a polyfit without those that are a fit to the noise or
    to the variation outside the eclipses, and the shallower one of two that overlap (as ligeor does).
    """
    kept = sorted((eclipse for eclipse in eclipses if eclipse[1] > 0.5 * scatter and eclipse[0] < MAX_WIDTH), key=lambda eclipse: -eclipse[1])
    if len(kept) == 2:
        distance = kept[0][2] - kept[1][2]
        if abs(distance - np.round(distance)) < max(kept[0][0], kept[1][0]):
            kept.pop()
    return kept


def _as_dict(eclipses):
    """The (width, depth, phase) of up to two eclipses as a dictionary with ECLIPSE_KEYS, the deepest one as the primary."""
    eclipses = sorted(eclipses, key=lambda eclipse: -eclipse[1])
    eclipses += [(np.nan, np.nan, np.nan)] * (2 - len(eclipses))
    (w1, d1, p1), (w2, d2, p2) = eclipses
    return dict(zip(ECLIPSE_KEYS, map(float, (w1, w2, d1, d2, p1 % 1, p2 % 1))))


def fit_geometry(phases, fluxes, ferrs=None):
    """
    Fits both models to a light curve. Returns the widths, depths and phases of the eclipses by the
    names that they have in the EB model, such as 'prim_width_2g', with None for those not found.
    Raises a ValueError if there are too few points.
    """
    twog = fit_twogaussian(phases, fluxes, ferrs)
    chain = fit_polyfit(phases, fluxes, ferrs, eclipses=twog['starts'])
    return {
        f'{key}_{model}': None if np.isnan(value) else value
        for model, fit in (('pf', chain), ('2g', twog)) for key, value in fit['eclipses'].items()
    }
