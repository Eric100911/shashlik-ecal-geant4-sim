"""Diphoton mass and resolution estimators."""

import numpy as np

from pi0_clusters import PITCH


def features(x):
    phase = 2 * np.pi * x / PITCH
    return np.stack((x, np.sin(phase), np.sin(2 * phase)), axis=-1)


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
