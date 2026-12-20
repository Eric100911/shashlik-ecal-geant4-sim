"""Transfer the single-photon calibrations, reconstruct masses and measure closure."""
import json
from pathlib import Path

import numpy as np

from pi0_clusters import DISTANCE, HALF, OUT, PITCH

CAL = Path('output/reco/energy/calibration.json')
ANG = Path('output/reco/position/angles.npz')
LABELS = dict(front="Front", fixed="175 mm", depth="Measured z",
              angle="Angle map", hybrid="Map + z")


def features(x):
    phase = 2 * np.pi * x / PITCH
    return np.stack((x, np.sin(phase), np.sin(2 * phase)), axis=-1)


def train_angle():
    photons = np.load(ANG)
    x, t = photons["reco_xy"], photons["true_xy"]
    keep = (photons["train"] & (photons["cluster_mev"] > 0)
            & (np.abs(t).max(axis=1) <= HALF - PITCH))
    beta = np.linalg.lstsq(features(x[keep].ravel()), t[keep].ravel() / DISTANCE, rcond=None)[0]
    return beta, int(keep.sum())


def directions(xy, z, beta):
    angular = features(xy) @ beta
    slopes = dict(front=xy / DISTANCE,
                  fixed=xy / (DISTANCE + 175.),
                  depth=xy / (DISTANCE + z[:, :, None]),
                  angle=angular,
                  # Replace the fitted effective lever arm by the measured one.
                  hybrid=angular / (beta[0] * (DISTANCE + z[:, :, None])))
    unit = {}
    for name, slope in slopes.items():
        vec = np.concatenate([slope, np.ones_like(slope[:, :, :1])], axis=2)
        unit[name] = vec / np.linalg.norm(vec, axis=2, keepdims=True)
    return unit


def mass(energy, dirs):
    if energy.ndim != 2 or energy.shape[1] != 2 or dirs.shape != (*energy.shape, 3):
        raise ValueError("Expected energy (events, 2) and directions (events, 2, 3)")
    if not np.isfinite(energy).all() or (energy <= 0).any():
        raise ValueError("Photon energies must be finite and strictly positive")
    if not np.isfinite(dirs).all() or not np.allclose(
            np.linalg.norm(dirs, axis=-1), 1, rtol=0, atol=1e-8):
        raise ValueError("Photon directions must be finite unit vectors")
    # For unit vectors, |u-v|^2 = 2(1-cos theta). No small-angle approximation.
    return np.sqrt(energy[:, 0] * energy[:, 1]) * np.linalg.norm(dirs[:, 0] - dirs[:, 1], axis=-1)


def estimate(x):
    q16, median, q84 = np.quantile(x, [0.16, 0.5, 0.84], axis=-1)
    return np.stack([median, (q84-q16)/2], axis=-1)


def compare(masses):
    """Shared resample indices give paired uncertainties conditional on calibration."""
    x = np.stack([masses[k] for k in LABELS])
    estimates = estimate(x)
    rng = np.random.default_rng(20261215)
    B = np.array([estimate(x[:, rng.integers(x.shape[1], size=x.shape[1])]) for _ in range(500)])
    errors = B.std(axis=0, ddof=1)
    print("method: median, w68, errors, relative width [%]")
    for label, (med, width), err in zip(LABELS, estimates, errors):
        print(label, med, width, err, 100*width/med)
    for i, j in [(2, 1), (3, 2), (4, 3)]:
        print(f"{list(LABELS)[i]} - {list(LABELS)[j]}:",
              estimates[i]-estimates[j], (B[:, i] - B[:, j]).std(axis=0, ddof=1))
    return estimates, errors, B


def main():
    data = np.load(OUT / "clusters.npz")
    if len(data["event_id"]) != 10000:
        raise ValueError("Expected 10,000 v01 pi0 records")
    cal = json.loads(CAL.read_text())
    beta, n_train = train_angle()
    print("Training count, beta, effective depth", n_train, beta, 1/beta[0]-DISTANCE)
    accept = data["selected"]
    raw, xy, z = data["raw"], data["xy"], data["z"]
    energy = cal['a'] * raw + 1000 * cal['b']
    low = cal['a_low'] * raw + 1000 * cal['b_low']
    unit = directions(xy, z, beta)
    masses = {k: mass(energy[accept], u[accept]) for k, u in unit.items()}
    for m in masses.values():
        assert np.isfinite(m).all()
    mederr, unc, boot = compare(masses)
    print("Low energy calibration, angle:", estimate(mass(low[accept], unit["angle"][accept])))
    print("z quantiles", np.quantile(z[accept], [.16, .50, .84]))
    print("Mass tails:", np.histogram(masses['angle'], [0, 60, 210, np.inf])[0])

    # All pi0 truth comparisons start after reconstruction and selection.
    E, p, true_xy = data["true_energy"], data["true_p"], data["true_xy"]
    truth_m = mass(E, p/E[:, :, None])
    np.testing.assert_allclose(truth_m, 134.9768, atol=1.e-3)
    print("Truth mass range", truth_m.min(), truth_m.max())
    inside = data["inside"].all(axis=1)
    front = xy * DISTANCE / (DISTANCE + 175.)
    distances = np.linalg.norm(front[:, :, None] - true_xy[:, None, :], axis=3)
    # Choose the one-to-one permutation minimizing the larger of the two residuals.
    worst = np.minimum(np.maximum(distances[:, 0, 0], distances[:, 1, 1]),
                       np.maximum(distances[:, 0, 1], distances[:, 1, 0]))
    match = inside & (worst < PITCH)
    print("total, inside, selected, inside & selected, matched", len(raw), inside.sum(),
          accept.sum(), (inside & accept).sum(), (match & accept).sum())
    for thr in (25, 50, 100, 150, 200):
        take = raw.min(axis=1) >= thr
        print("threshold, candidates, matched, unmatched:", thr, take.sum(),
              (take & match).sum(), (take & ~match).sum())
    for label, mask in {"full":accept, "matched":accept & match,
                        "interior":accept & match & (np.abs(true_xy).max(axis=(1,2)) <= HALF-PITCH),
                        "edge":accept & match & (np.abs(true_xy).max(axis=(1,2)) > HALF-PITCH)}.items():
        print(label, mask.sum(), "Median & w68 [MeV]")
        # Symmetric product and opening angle do not require sorting daughters.
        for desc, en, u in [("both reco", energy, unit['angle']),
                            ("true E", E, unit['angle']), ("true dir", energy, p/E[:, :, None])]:
            print(desc, estimate(mass(en[mask], u[mask])))

    n = len(raw)
    values = dict(run_id=data['run_id'], event_id=data['event_id'], selected=accept,
                  reco_energy_mev=np.where(accept[:, None], energy, np.nan),
                  inside=inside, matched=match & accept, worst_distance_mm=worst)
    for key in LABELS:
        values['mass_'+key] = np.full(n, np.nan)
        values['mass_'+key][accept] = masses[key]
        values['dir_'+key] = np.where(accept[:, None, None], unit[key], np.nan)
    np.savez_compressed(OUT / "masses.npz", **values)
    np.savez(OUT / 'summary.npz', method=list(LABELS), beta=beta, estimates=mederr,
             errors=unc, bootstrap=boot, n_angle=n_train)


if __name__ == "__main__":
    main()
