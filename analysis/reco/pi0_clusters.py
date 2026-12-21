"""Find diphoton clusters and project decay truth to the front face."""
import logging

import awkward as ak
import numpy as np
from scipy.ndimage import binary_dilation, label, maximum_filter

PITCH = 40.4
DISTANCE = 5000.
HALF = 5 * PITCH
THRESHOLD = 100.  # Raw MeV per cluster. No cut on mass or total energy.
LOGGER = logging.getLogger(__name__)
NEIGHBOURHOOD = np.ones((3, 3), dtype=bool)
CELL_INDEX = np.column_stack((np.arange(100) % 10, np.arange(100) // 10))
NEIGHBOUR_OFFSETS = np.argwhere(NEIGHBOURHOOD) - 1
NEIGHBOUR_OFFSETS = NEIGHBOUR_OFFSETS[np.any(NEIGHBOUR_OFFSETS != 0, axis=1)]


def recenter_plateaus(plane, maximum, peaks, centers, source, event_ids):
    """Replace each regional maximum by one peak and one window center."""
    grid = plane.reshape(-1, 10, 10)
    padded = np.pad(grid, ((0, 0), (1, 1), (1, 1)))
    rows, cells = np.nonzero(peaks)
    x, y = CELL_INDEX[cells].T + 1
    dy, dx = NEIGHBOUR_OFFSETS.T
    adjacent = padded[rows[:, None], y[:, None] + dy, x[:, None] + dx]
    tied = np.zeros_like(peaks)
    tied[rows, cells] = (adjacent == plane[rows, cells, None]).any(axis=1)

    for row in np.flatnonzero(tied.any(axis=1)):
        for cell in np.flatnonzero(tied[row]):
            if not tied[row, cell]:
                continue
            height = plane[row, cell]
            components, _ = label(grid[row] == height, structure=NEIGHBOURHOOD)
            component = components == components.ravel()[cell]
            members = np.flatnonzero(component)
            tied[row, members] = False
            peaks[row, members] = False
            if np.any(maximum[row, members] > height):
                continue

            union = binary_dilation(component, structure=NEIGHBOURHOOD).ravel()
            centroid = np.average(CELL_INDEX[union], axis=0, weights=plane[row, union])
            lower = np.floor(centroid).astype(int)
            # Resolve a boundary toward the smaller ID, allowing for centroid roundoff.
            rounding_error = 8 * np.finfo(float).eps * 10
            ix, iy = lower + (centroid - lower > 0.5 + rounding_error)
            representative = members[0]
            peaks[row, representative] = True
            centers[row, representative] = 10 * iy + ix

            width, height_cells = np.ptp(CELL_INDEX[members], axis=0) + 1
            if max(width, height_cells) > 3:
                event_id = row if event_ids is None else event_ids[row]
                LOGGER.warning(
                    "%s event %s: equal-height plateau spans %dx%d cells "
                    "(%d cells at %.17g MeV); 3x3 window centered on cell %d",
                    source, event_id, width, height_cells, len(members), height,
                    centers[row, representative],
                )


def find_pairs(plane, *, merge_plateaus=True, source="input batch", event_ids=None):
    """Rank peaks by height and cell ID. Disable merging for the legacy audit."""
    maximum = maximum_filter(plane.reshape(-1, 10, 10), size=(1, 3, 3),
                             mode="constant").reshape(-1, 100)
    peaks = (plane == maximum) & (plane > 0)
    centers = np.broadcast_to(np.arange(100), plane.shape).copy()
    if merge_plateaus:
        recenter_plateaus(plane, maximum, peaks, centers, source, event_ids)
    first = np.argmax(np.where(peaks, plane, 0.), axis=1)
    # Two distinct maxima can map to the same window when a plateau surrounds another peak.
    first_center = np.take_along_axis(centers, first[:, None], axis=1)
    alternative = peaks & (centers != first_center)
    second = np.argmax(np.where(alternative, plane, 0.), axis=1)
    peak = np.column_stack((first, second))
    seed = np.take_along_axis(centers, peak, axis=1)
    valid = np.column_stack((peaks.any(axis=1), alternative.any(axis=1)))
    seed_energy = np.where(valid, np.take_along_axis(plane, peak, axis=1), 0.)
    delta = CELL_INDEX - CELL_INDEX[seed, None]
    window = np.max(np.abs(delta), axis=-1) <= 1
    window &= valid[:, :, None]
    shared = window.all(axis=1)
    d2 = np.sum(delta ** 2, axis=-1)
    weights = window.astype(float)
    for j in (0, 1):
        fraction = seed_energy[:, j] / np.maximum(seed_energy.sum(axis=1), 1e-30)
        split = np.where(d2[:, j] == d2[:, 1-j], fraction[:, None], d2[:, j] < d2[:, 1-j])
        weights[:, j] = np.where(shared, split, weights[:, j])
    np.testing.assert_allclose(weights.sum(axis=1), window.any(axis=1), atol=1e-12)
    seed[~valid] = -1
    return seed, weights, shared


def truth(t):
    assert ak.all(ak.num(t.GEN_decay_pdgid) == 2) and ak.all(t.GEN_decay_pdgid == 22)
    energy = ak.to_numpy(t.GEN_decay_E)
    p = np.stack([ak.to_numpy(t["GEN_decay_p" + k]) for k in "xyz"], axis=-1)
    np.testing.assert_allclose(energy.sum(axis=1), ak.to_numpy(t.GEN_E), rtol=0, atol=1e-4)
    np.testing.assert_allclose(np.linalg.norm(p, axis=2), energy, rtol=0, atol=1e-5)
    parent_p = np.column_stack([ak.to_numpy(t["GEN_p" + axis]) for axis in "xyz"])
    np.testing.assert_allclose(p.sum(axis=1), parent_p, rtol=0, atol=1e-4)
    np.testing.assert_allclose(ak.to_numpy(t.GEN_z_init), -DISTANCE, rtol=0, atol=1e-9)
    for axis in "xy":
        np.testing.assert_allclose(ak.to_numpy(t[f"GEN_{axis}_init"]), 0, rtol=0, atol=1e-9)
    pz = p[:, :, 2]
    impact = DISTANCE * p[:, :, :2] / pz[:, :, None]
    return dict(true_energy=energy, true_p=p, true_xy=impact,
                inside=(pz > 0) & (np.abs(impact) < HALF).all(axis=2))
