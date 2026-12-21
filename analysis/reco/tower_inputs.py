"""Read v02 manifest shards and reconstruct clusters from projected towers."""

import argparse
import csv
import re
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

from energy_inputs import ENERGIES, single_cluster
from pi0_clusters import DISTANCE, PITCH, THRESHOLD, find_pairs, truth


TAG = "20261215-v02_G4_POLYSTYRENE"
LOCAL_MANIFEST = Path("data/manifest.csv")
MANIFEST_PATHS = (
    LOCAL_MANIFEST,
    Path(f"calo-reco-{TAG}/manifest.csv"),
    Path(f"output/calo-reco-{TAG}/manifest.csv"),
)
OUTPUT = Path("output/reco")
PDG = {"gamma": 22, "electron": 11, "piplus": 211, "pi0": 111}
READOUT = ["RAW_PS_Energy", "RAW_ECAL_Energy", "RAW_SPD_Energy"]
VERTEX = [f"GEN_{axis}_init" for axis in "xyz"]
TRUTH = ["GEN_pdgid", "GEN_E", "GEN_px", "GEN_py", "GEN_pz", *VERTEX]
DECAY = [f"GEN_decay_{field}" for field in ("pdgid", "E", "px", "py", "pz")]


def xy_maps(events, n_layers, n_cells):
    """The only operation on individual ECAL layers is summing them into xy."""
    ps, ecal, spd = [ak.to_numpy(events[field]) for field in READOUT]
    expected = [(len(events), n_cells), (len(events), n_layers * n_cells), (len(events), n_cells)]
    for name, values, shape in zip(READOUT, (ps, ecal, spd), expected):
        if values.shape != shape or not np.isfinite(values).all() or np.any(values < 0):
            raise ValueError(f"Invalid deposits in {name}")
    return ps + ecal.reshape(len(events), n_layers, n_cells).sum(axis=1), spd


def cluster_observables(towers, centers, outer):
    total = towers.sum(axis=-1)
    safe = np.where(total > 0, total, np.nan)[..., None]
    return dict(raw_GeV=total / 1000, xy_mm=(towers @ centers) / safe,
                outer_fraction=(towers @ outer) / safe)


def read_shard(root_dir, row, cells, centers, outer):
    path = root_dir / row["file"]
    particle = row["particle"]
    expected = int(row["events"])
    energy = int(row["total_GeV"])
    with path.open("rb") as stream, uproot.open(stream, use_threads=False) as root:
        meta = root["metadata"].arrays(library="np")
        fields = ["run_id", "event_id", *TRUTH, *READOUT]
        if particle == "pi0":
            fields.extend(DECAY)
        events = root["events"].arrays(fields, library="ak")

    required = dict(active_material="G4_POLYSTYRENE", detector_version="v02",
                    production_date=row["tag"][:8], run_id=0, nx=10, ny=10, layer_count=66,
                    cell_size_x_mm=PITCH, cell_size_y_mm=PITCH, spd_thickness_mm=15.,
                    gap_thickness_mm=13., converter_thickness_mm=15., ps_thickness_mm=15.,
                    absorber_thickness_mm=2., active_thickness_mm=4.,
                    random_seed_1=int(row["seed1"]), random_seed_2=int(row["seed2"]))
    if any(list(meta[key]) != [value] for key, value in required.items()):
        raise ValueError(f"{path}: metadata differs from manifest or detector configuration")
    if (len(events) != expected or not ak.all(events.run_id == 0)
            or not all(ak.all(np.isfinite(events[field])) for field in TRUTH)
            or not np.array_equal(ak.to_numpy(events.event_id), np.arange(expected))):
        raise ValueError(f"{path}: invalid shard size or event keys")
    if not ak.all((events.GEN_pdgid == PDG[particle]) & (abs(events.GEN_E - 1000 * energy) < 1e-5)
                  & (events.GEN_x_init == 0) & (events.GEN_y_init == 0)
                  & (events.GEN_z_init == -DISTANCE) & (events.GEN_pz > 0)):
        raise ValueError(f"{path}: unexpected primary truth or vertex")

    plane, spd = xy_maps(events, int(meta["layer_count"][0]), len(cells))
    result = dict(file_name=np.repeat(row["file"], expected), run_id=ak.to_numpy(events.run_id),
                  event_id=ak.to_numpy(events.event_id), plane_mev=plane, spd_mev=spd,
                  beam=np.repeat(row["beam"], expected), split=np.repeat(row["split"], expected),
                  particle=np.repeat(particle, expected), total_GeV=np.full(expected, energy),
                  tag=np.repeat(row["tag"], expected))
    if particle == "pi0":
        seed, weights, shared = find_pairs(plane, source=path.name, event_ids=result["event_id"])
        result.update(cluster_observables(plane[:, None] * weights, centers, outer))
        result.update(seed=seed, shared_mev=np.sum(shared * plane, axis=1), **truth(events))
        result["selected"] = (1000 * result["raw_GeV"] >= THRESHOLD).all(axis=1)
    else:
        seed, window = single_cluster(plane, cells)
        result.update(cluster_observables(window, centers, outer))
        result["seed"] = np.where(result["raw_GeV"] > 0, seed, -1)
        result["true_xy"] = np.column_stack([
            ak.to_numpy(events[f"GEN_{axis}_init"] - events.GEN_z_init * events[f"GEN_p{axis}"] / events.GEN_pz)
            for axis in "xy"
        ])
    return result


def run(manifest, output):
    root_dir = manifest.parent / "root"
    with manifest.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    names = [row["file"] for row in rows]
    if not rows or len(set(names)) != len(names) or any(Path(name).name != name for name in names):
        raise ValueError("Manifest must contain unique shard filenames relative to root/")
    tags = {row["tag"] for row in rows}
    if (len(tags) != 1 or not re.fullmatch(r"[0-9]{8}-(?:v02_)?G4_POLYSTYRENE", next(iter(tags)))
            or any(row["active_material"] != "G4_POLYSTYRENE" or row["split"] not in {"train", "test"}
                   for row in rows)):
        raise ValueError("Expected one v02 Polystyrene campaign with fixed train/test partitions")
    expected_photons = {(beam, energy, split)
                        for beam, energies in (("uniform_cone", ENERGIES), ("wideCone60mrad", (1, 2, 5)))
                        for energy in energies for split in ("train", "test")}
    coverage = {(row["beam"], int(row["total_GeV"]), row["split"]) for row in rows
                if row["particle"] == "gamma" and int(row["events"]) > 0}
    if (not expected_photons <= coverage or not any(row["particle"] == "pi0" for row in rows)
            or any(row["particle"] not in PDG or int(row["events"]) <= 0 for row in rows)):
        raise ValueError("Missing v02 photon train/test coverage or diphoton sample")
    seeds = [(int(row["seed1"]), int(row["seed2"])) for row in rows]
    if len(set(seeds)) != len(seeds):
        raise ValueError("Duplicate random seed pairs in manifest")
    layers = np.genfromtxt(root_dir / "layer_geometry.csv", names=True, delimiter=",")
    np.testing.assert_array_equal(layers["layer"], np.arange(66))
    np.testing.assert_array_equal(layers["first_voxel_id"], 100 * np.arange(66))
    np.testing.assert_allclose(layers["active_z_mm"], 75 + 6 * np.arange(66), rtol=0, atol=1e-9)
    cells = np.genfromtxt(root_dir / "cell_geometry.csv", names=True, delimiter=",")
    np.testing.assert_array_equal(cells["cell_id"], np.arange(100))
    np.testing.assert_array_equal(cells["cell_id"], cells["ix"] + 10*cells["iy"])
    centers = np.column_stack([cells[f"{axis}_center_mm"] for axis in "xy"])
    np.testing.assert_allclose(centers, PITCH * np.column_stack([cells["ix"]-4.5, 4.5-cells["iy"]]))
    outer = np.column_stack([np.isin(cells[index], (0, 9)) for index in ("ix", "iy")])
    output.mkdir(parents=True, exist_ok=True)
    groups = {"single": [], "pi0": []}
    for row in rows:
        key = "pi0" if row["particle"] == "pi0" else "single"
        groups[key].append(read_shard(root_dir, row, cells, centers, outer))
    for name, shards in groups.items():
        data = {field: np.concatenate([shard[field] for shard in shards]) for field in shards[0]}
        np.savez_compressed(output / f"{name}.npz", **data)
        print(f"{name}: {len(data['file_name'])} events from {len(shards)} shards", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path,
                        help=f"default: {LOCAL_MANIFEST}, with archived dataset fallback")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    manifest = args.manifest
    if manifest is None:
        manifest = next((path for path in MANIFEST_PATHS if path.is_file()), None)
        if manifest is None:
            parser.error(f"No manifest found. Place it at {LOCAL_MANIFEST} or pass --manifest.")
    run(manifest, args.output)
