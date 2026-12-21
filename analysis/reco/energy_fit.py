"""Gaussian core fits, energy scale and resolution."""

import numpy as np
from scipy.optimize import least_squares, root
from scipy.special import ndtr


def core(x):
    """Gaussian MLE conditional on being inside a robustly selected window.

    The truncated-normal likelihood scores match its conditional moments to
    the data moments. Work in units of the robust half width for stability.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or len(x) < 5 or not np.isfinite(x).all():
        raise ValueError("Expected at least five finite energies for Gaussian core fit")
    q16, median, q84 = np.percentile(x, [16, 50, 84])
    scale = 0.5 * (q84 - q16)
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("Gaussian core fit requires positive spread")
    y = (x - median) / scale
    kept = y[np.abs(y) <= 2.5]
    if len(kept) < 5 or kept.var() <= 0:
        raise ValueError("Too few distinct energies inside the Gaussian core window")
    mean, var = kept.mean(), kept.var()

    def scores(par):
        mu, sigma = par
        lo, hi = (-2.5 - mu) / sigma, (2.5 - mu) / sigma
        norm = ndtr(hi) - ndtr(lo)
        a = np.exp(-lo**2 / 2) / (np.sqrt(2 * np.pi) * norm)
        b = np.exp(-hi**2 / 2) / (np.sqrt(2 * np.pi) * norm)
        return (mu + sigma * (a - b) - mean,
                sigma**2 * (1 + lo * a - hi * b - (a - b)**2) - var)

    solution = root(scores, [0., 1.])
    if (not solution.success or not np.isfinite(solution.x).all() or solution.x[1] <= 0
            or not np.allclose(scores(solution.x), 0, rtol=0, atol=1e-7)):
        raise ValueError('Gaussian core fit failed')
    return median + solution.x[0] * scale, solution.x[1] * scale, len(kept)


def estimate(data, rng, repetitions):
    mu, sigma, count = core(data)
    samples = np.array([core(rng.choice(data, len(data)))[:2] for _ in range(repetitions)])
    return mu, sigma, count, samples


def calibrate(E, measured, errors):
    E, measured, errors = map(np.asarray, (E, measured, errors))
    if (E.ndim != 1 or E.shape != measured.shape or E.shape != errors.shape
            or len(E) < 2 or len(np.unique(E)) != len(E)
            or any(not np.isfinite(v).all() or (v <= 0).any() for v in (E, measured, errors))):
        raise ValueError("Invalid nominal energies, Gaussian peaks or fit errors")
    # Only the measured abscissa fluctuates: fit raw = slope*E + intercept.
    design = np.column_stack((E, np.ones_like(E))) / errors[:, None]
    slope, intercept = np.linalg.lstsq(design, measured / errors, rcond=None)[0]
    if not np.isfinite([slope, intercept]).all() or slope <= 0:
        raise ValueError("Energy calibration must have a finite positive slope")
    return 1. / slope, -intercept / slope


def model(E, squares):
    return np.sqrt(squares[0] / E + squares[1] + squares[2] / E**2)


def resolution(E, r, err):
    # Fit squared coefficients in units close to one, imposing physical bounds.
    unit = np.array([.1, .005, .05])**2
    fit = least_squares(lambda p: (model(E, p * unit) - r) / err,
                        np.ones(3), bounds=(0., np.inf))
    if not fit.success:
        raise ValueError('Resolution fit failed')
    return np.sqrt(fit.x * unit)
