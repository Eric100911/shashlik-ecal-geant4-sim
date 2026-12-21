"""Fit independent and coupled energy/position maps on v02 single photons."""

import numpy as np
from scipy.optimize import least_squares

from energy_fit import calibrate, core
from energy_inputs import ENERGIES
from pi0_clusters import HALF, PITCH
from pi0_mass import features


def energy_scale(data, excluded_energy=None):
    train = ((data["particle"] == "gamma") & (data["beam"] == "uniform_cone")
             & (data["split"] == "train") & (data["raw_GeV"] > 0))
    nominal = [energy for energy in ENERGIES if energy != excluded_energy]
    peaks = [core(data["raw_GeV"][train & (data["total_GeV"] == energy)]) for energy in nominal]
    mean, sigma, count = np.asarray(peaks).T
    return calibrate(np.asarray(nominal), mean, sigma / np.sqrt(count))


def position_terms(xy):
    # The same odd function describes x and y. Edge terms see measured coordinates.
    periodic = features(xy)
    periodic[..., 0] /= PITCH
    edge = (np.sign(xy)[..., None]
            * np.maximum(abs(xy)[..., None] - [155., 170., 177.], 0.) / 10.)
    return np.concatenate((periodic, edge), axis=-1)


def energy_coordinate(energy, energy_range):
    endpoints = np.asarray(energy_range)
    if not np.isfinite(endpoints).all() or not 0 < endpoints[0] < endpoints[1]:
        raise ValueError("Expected a finite increasing positive energy range")
    low, high = np.log(endpoints)
    valid = np.isfinite(energy) & (energy > 0)
    bounded = np.where(valid, np.clip(energy, *endpoints), np.nan)
    return 2 * (np.log(bounded) - low) / (high - low) - 1


def response_terms(xy, outer):
    distance = np.maximum(abs(xy) - 155., 0.) / 25.
    return np.stack(((outer**2).sum(axis=-1), (outer**4).sum(axis=-1),
                     (distance * outer).sum(axis=-1), outer.prod(axis=-1)), axis=-1)


def position_at_energy(terms, energy, energy_range, coefficients):
    t = energy_coordinate(energy, energy_range)[..., None]
    return terms @ coefficients[0] + t * (terms @ coefficients[1])


def response_energy(energy, design, coefficients):
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        return energy * np.exp(design @ coefficients)


def response_design(xy, outer, energy, energy_range):
    shape = response_terms(xy, outer)
    t = energy_coordinate(energy, energy_range)[..., None]
    return np.concatenate((shape, shape*t), axis=-1)


def fit(data, excluded_energy=None):
    scale = energy_scale(data, excluded_energy)
    wide = (data["particle"] == "gamma") & (data["beam"] == "wideCone60mrad")
    inside = (abs(data["true_xy"]) <= HALF).all(axis=1)
    train = wide & inside & (data["raw_GeV"] > 0) & (data["split"] == "train")
    if excluded_energy is not None:
        train &= data["total_GeV"] != excluded_energy
    xy, outer, true_xy = (data[key][train] for key in ("xy_mm", "outer_fraction", "true_xy"))
    true_energy = data["total_GeV"][train]
    raw_energy = np.polyval(scale, data["raw_GeV"][train])
    if not len(true_energy) or not np.isfinite(raw_energy).all() or (raw_energy <= 0).any():
        raise ValueError("Invalid wide-angle calibration sample")
    energy_range = int(true_energy.min()), int(true_energy.max())
    terms = position_terms(xy)
    design = response_design(xy, outer, raw_energy, energy_range)
    sigma_xy, sigma_log = 3., .075
    n_pos = terms.shape[-1]
    n_energy = design.shape[-1]

    separate = least_squares(lambda beta: ((terms @ beta - true_xy)/sigma_xy).ravel(),
                             np.zeros(n_pos), loss="soft_l1")

    def joint_residual(params):
        response = params[:n_energy]
        position = params[n_energy:].reshape(2, n_pos)
        corrected_energy = response_energy(raw_energy, design, response)
        corrected_xy = position_at_energy(terms, corrected_energy, energy_range, position)
        # Relative energy residual and both position residuals fit the same photons.
        return np.concatenate((np.log(corrected_energy/true_energy)/sigma_log,
                               ((corrected_xy-true_xy)/sigma_xy).ravel(),
                               response/.4, position[1]/8.))

    initial = np.r_[np.zeros(n_energy), separate.x, np.zeros(n_pos)]
    joint = least_squares(joint_residual, initial, loss="soft_l1")
    if not separate.success or not joint.success:
        raise ValueError(f"Calibration fit failed: {separate.message}, {joint.message}")
    return dict(energy_scale=list(scale), energy_range_GeV=energy_range, n_wide_train=int(train.sum()),
                position_separate=separate.x.tolist(), energy_joint=joint.x[:n_energy].tolist(),
                position_joint=joint.x[n_energy:].reshape(2,n_pos).tolist(),
                position_scale_mm=sigma_xy, log_energy_scale=sigma_log)


def predict(model, raw, xy, outer):
    baseline = np.polyval(model["energy_scale"], raw)
    energy_range = model["energy_range_GeV"]
    terms = position_terms(xy)
    design = response_design(xy, outer, baseline, energy_range)
    joint = response_energy(baseline, design, model["energy_joint"])
    separate_xy = terms @ model["position_separate"]
    joint_xy = position_at_energy(terms, joint, energy_range, np.asarray(model["position_joint"]))
    return {"energy_only": (baseline, xy), "separate": (baseline, separate_xy),
            "joint": (joint, joint_xy)}
