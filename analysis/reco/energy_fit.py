"""Fit PS+ECAL calibration on even events, validate on odd events."""
import csv
import json

import numpy as np
from scipy.optimize import least_squares, root
from scipy.special import ndtr

from energy_inputs import ENERGIES, OUT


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


def main():
    E = np.array(ENERGIES)
    rng = np.random.default_rng(42690)
    nboot = 500
    samples = [np.load(OUT / f'gamma_{e}.npz') for e in E]
    fit = [estimate(t['raw'][t['train']], rng, nboot) for t in samples]
    m = np.array([s[0] for s in fit])
    replicas = np.array([s[3][:, 0] for s in fit]).T
    dm = replicas.std(axis=0, ddof=1)
    a, b = calibrate(E, m, dm)
    a_low, b_low = calibrate(E[:4], m[:4], dm[:4])
    ab = np.array([calibrate(E, r, dm) for r in replicas])
    line_chi2 = sum(((a * m + b - E) / (a * dm))**2)
    result = dict(a=a, b=b, a_low=a_low, b_low=b_low, units='GeV = a * raw_GeV + b',
                  bootstrap_std=ab.std(axis=0, ddof=1).tolist(), line_chi2=line_chi2,
                  line_df=6, training='event_id even', bootstrap_replicas=nboot)
    print(result, flush=True)
    (OUT / 'calibration.json').write_text(json.dumps(result, indent=2) + '\n')

    test = [t['raw'][~t['train']] for t in samples]
    validation = [estimate(x, rng, nboot) for x in test]
    mu = a * np.array([s[0] for s in validation]) + b
    r = a * np.array([s[1] for s in validation]) / E
    sampled = np.array([s[3] for s in validation]).transpose(1, 0, 2)
    mu_reps = ab[:, :1] * sampled[:, :, 0] + ab[:, 1:]
    r_reps = ab[:, :1] * sampled[:, :, 1] / E
    dr = r_reps.std(axis=0, ddof=1)
    pars = resolution(E, r, dr)
    p_reps = np.array([resolution(E, v, dr) for v in r_reps])
    res = dict(coefficients=pars.tolist(), bootstrap_16_84=np.percentile(p_reps, [16, 84], axis=0).tolist(),
               chi2=np.sum(((model(E, pars**2)-r)/dr)**2), df_nominal=5)
    print(res)
    (OUT / 'resolution.json').write_text(json.dumps(res, indent=2) + '\n')
    records = []
    for i, (t, e) in enumerate(zip(samples, E)):
        cal = a * test[i] + b
        record = dict(energy_GeV=e, train_mu_GeV=m[i], train_err_GeV=dm[i],
                      train_kept=fit[i][2], test_mu_GeV=mu[i],
                      test_err_GeV=mu_reps[:, i].std(ddof=1), test_kept=validation[i][2],
                      core_resolution=r[i], resolution_error=dr[i],
                      full_std_over_E=cal.std(ddof=1)/e, full_mean_GeV=cal.mean(),
                      bias=mu[i]/e-1, p16_GeV=np.percentile(cal,16), p84_GeV=np.percentile(cal,84))
        for axis in 'xy':
            delta = (t[axis] - t[axis + '0'])[~t['train']]
            slope = t[axis + '_slope'][~t['train']]
            r16, r84 = np.percentile(delta, [16, 84])
            record.update({axis + '_mean_mm': delta.mean(), axis + '_std_mm': delta.std(ddof=1),
                           axis + '_half68_mm': (r84-r16)/2,
                           axis + '_std175_mm': (delta-175*slope).std(ddof=1)})
        records.append(record)
    with (OUT / 'response.csv').open('w') as f:
        writer = csv.DictWriter(f, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)


if __name__ == '__main__':
    main()
