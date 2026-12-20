"""Build two-cluster candidates for the v01 sample; truth is kept separate."""
import logging
from pathlib import Path

import awkward as ak
import numpy as np
import uproot
from scipy.ndimage import binary_dilation, label, maximum_filter

ROOT = Path("output/production/20261214-v01/root")
OUT = Path("output/reco/pi0")
FIG = Path("docs/reco/figures")
PITCH = 40.4
DISTANCE = 5000.
HALF = 5 * PITCH
THRESHOLD = 100.  # Raw MeV per cluster. No cut on mass or total energy.
LOGGER = logging.getLogger(__name__)
NEIGHBOURHOOD = np.ones((3, 3), dtype=bool)
CELL_INDEX = np.column_stack((np.arange(100) % 10, np.arange(100) // 10))
NEIGHBOUR_OFFSETS = np.argwhere(NEIGHBOURHOOD) - 1
NEIGHBOUR_OFFSETS = NEIGHBOUR_OFFSETS[np.any(NEIGHBOUR_OFFSETS != 0, axis=1)]


def geometry():
    cells = np.genfromtxt(ROOT / "cell_geometry.csv", names=True, delimiter=",")
    layers = np.genfromtxt(ROOT / "layer_geometry.csv", names=True, delimiter=",")
    np.testing.assert_array_equal(cells["cell_id"], np.arange(100))
    np.testing.assert_array_equal(layers["first_voxel_id"], 100 * np.arange(66))
    xy = np.column_stack([cells["x_center_mm"], cells["y_center_mm"]])
    np.testing.assert_allclose(xy, np.array([(x - 4.5, 4.5 - y)
                                             for y in range(10) for x in range(10)]) * PITCH)
    # The PS is one active sheet from 56 to 71 mm.
    return xy, np.r_[63.5, layers["active_z_mm"]]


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


def reconstruct(active, xy, depth, *, source="input batch", event_ids=None):
    """Only detector deposits and geometry enter reconstruction."""
    plane = active.sum(axis=1)
    seed, weights, shared = find_pairs(plane, source=source, event_ids=event_ids)
    towers = plane[:, None] * weights
    raw = towers.sum(axis=2)
    safe = np.where(raw > 0, raw, np.nan)
    center = towers @ xy / safe[:, :, None]
    z = np.einsum("nlc,njc,l->nj", active, weights, depth) / safe
    finite = z[np.isfinite(z)]
    assert np.all((finite >= depth.min()-1e-6) & (finite <= depth.max()+1e-6))
    return dict(plane=plane, seed=seed, raw=raw, xy=center, z=z,
                shared_mev=np.sum(shared * plane, axis=1),
                selected=(raw >= THRESHOLD).all(axis=1))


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


def checks():
    plane = np.zeros((4, 100))
    plane[0, [0, 2, 1]] = [24, 12, 9]
    plane[1, [22, 34, 23]] = [31, 20, 6]
    plane[2, [9, 10]] = [44, 55]
    seed, w, _ = find_pairs(plane)
    np.testing.assert_array_equal(seed, [[0, 2], [22, 34], [10, 9], [-1, -1]])
    np.testing.assert_allclose(w[0, :, 1], [2/3, 1/3])
    np.testing.assert_allclose(w[1, :, 23], [1, 0])
    np.testing.assert_array_equal(w[2].sum(axis=1), [6, 4])
    assert w[3].sum() == 0

    plane = np.zeros((6, 100))
    plane[0, [44, 45]] = 120
    plane[1, [44, 45, 46]] = 120
    plane[2, [44, 45, 46, 47]] = [120, 120, 120, 130]
    plane[3, [44, 45]] = [np.nextafter(120., np.inf), 120]
    plane[4, [44, 55]] = 120
    plane[5, [44, 46]] = 120
    seed, weights, _ = find_pairs(plane)
    np.testing.assert_array_equal(seed, [[44, -1], [45, -1], [47, -1],
                                         [44, -1], [44, -1], [44, 46]])
    np.testing.assert_allclose((weights * plane[:, None]).sum(axis=(1, 2)),
                               [240, 360, 250, 240, 240, 240])


def main():
    checks()
    xy, depth = geometry()
    path, = ROOT.glob("pi0_010GeV_pi0To2Gamma_*Density0p964.root")
    pieces = []
    with path.open("rb") as stream, uproot.open(stream, use_threads=False) as root:
        assert root["events"].num_entries == 10000
        keys = ["run_id", "event_id", "RAW_PS_Energy", "RAW_ECAL_Energy", "GEN_decay_*",
                "GEN_x_init", "GEN_y_init", "GEN_z_init", "GEN_E", "GEN_px", "GEN_py", "GEN_pz"]
        for t in root["events"].iterate(filter_name=keys, step_size=250):
            assert ak.all((t.GEN_x_init == 0) & (t.GEN_y_init == 0) & (t.GEN_z_init == -DISTANCE))
            ecal = ak.to_numpy(t.RAW_ECAL_Energy).reshape(-1, 66, 100)
            active = np.concatenate([ak.to_numpy(t.RAW_PS_Energy)[:, None, :], ecal], axis=1)
            assert np.isfinite(active).all() and np.min(active) >= 0.
            reco = reconstruct(active, xy, depth, source=path.name, event_ids=ak.to_numpy(t.event_id))
            pieces.append(dict(run_id=ak.to_numpy(t.run_id), event_id=ak.to_numpy(t.event_id),
                               **reco, **truth(t)))
    result = {name: np.concatenate([part[name] for part in pieces]) for name in pieces[0]}
    np.testing.assert_array_equal(result["event_id"], np.arange(10000))
    assert np.all(result["run_id"] == 0)
    OUT.mkdir(exist_ok=True, parents=True)
    np.savez_compressed(OUT / "clusters.npz", **result)
    print("Total, both geometrically inside, candidate counts:",
          len(result["event_id"]), result["inside"].all(axis=1).sum(), result["selected"].sum())


if __name__ == "__main__":
    main()
