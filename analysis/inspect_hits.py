#!/usr/bin/env python3
"""Validate a calorimeter ROOT file and plot its raw energy deposits."""

import argparse
import csv
from pathlib import Path

import awkward as ak
import matplotlib
import numpy as np
import uproot

matplotlib.use("Agg")
from matplotlib import pyplot as plt


ACTIVE_LAYERS = {"spd": "SPD", "ps": "PS", "ecal": "ECAL active layer"}
DEPOSIT_COLUMNS = {
    **{f"{layer}_total_MeV": name for layer, name in ACTIVE_LAYERS.items()},
    "converter_edep_MeV": "Lead converter",
    "absorber_edep_MeV": "ECAL lead absorber",
}
ID_COLUMNS = ("run_id", "event_id", "gen_pdgid")
POSITION_COLUMNS = ("gen_x_mm", "gen_y_mm", "gen_z_mm")
DIRECTION_COLUMNS = ("gen_dir_x", "gen_dir_y", "gen_dir_z")
TRUTH_COLUMNS = ("gen_kinetic_energy_MeV", *POSITION_COLUMNS, *DIRECTION_COLUMNS)


def read_geometry(path):
    """Return ordered cell centers and the edges for each plot axis."""
    with path.open(newline="") as mapping:
        cells = sorted(csv.DictReader(mapping), key=lambda row: int(row["cell_id"]))
    if not cells:
        raise ValueError("The geometry mapping is empty")

    ix = np.array([int(cell["ix"]) for cell in cells])
    iy = np.array([int(cell["iy"]) for cell in cells])
    nx, ny = int(ix.max()) + 1, int(iy.max()) + 1
    cell_ids = np.array([int(cell["cell_id"]) for cell in cells])
    if nx < 2 or ny < 2:
        raise ValueError("At least two cell centers per axis are needed to infer the cell width")
    if (
        len(cells) != nx * ny
        or not np.array_equal(cell_ids, np.arange(nx * ny))
        or not np.array_equal(ix, cell_ids % nx)
        or not np.array_equal(iy, cell_ids // nx)
    ):
        raise ValueError("Geometry must cover the grid with cell_id = iy * Nx + ix")

    x = np.array([float(cell["x_center_mm"]) for cell in cells]).reshape(ny, nx)
    y = np.array([float(cell["y_center_mm"]) for cell in cells]).reshape(ny, nx)
    x_centers, y_centers = x[0, :], y[:, 0]
    if not np.allclose(x, x_centers) or not np.allclose(y, y_centers[:, None]):
        raise ValueError("Cell centers do not form a Cartesian grid")

    def cell_edges(centers):
        pitch = centers[1] - centers[0]
        expected = (np.arange(centers.size) - (centers.size - 1) / 2) * pitch
        if not np.isfinite(pitch) or pitch == 0 or not np.allclose(centers, expected):
            raise ValueError("Cell centers must be evenly spaced about zero in index order")
        return centers[0] + (np.arange(centers.size + 1) - 0.5) * pitch

    return x_centers, y_centers, cell_edges(x_centers), cell_edges(y_centers)


def read_phase2(tree, n_cells, layer_path):
    """Read GEN and RAW, and supply the 2D projections used by the original plots."""
    with layer_path.open(newline="") as source:
        layers = list(csv.DictReader(source))
    for index, row in enumerate(layers):
        if int(row["layer"]) != index or int(row["first_voxel_id"]) != index * n_cells:
            raise ValueError("Invalid ECAL layer order or voxel stride")
    z = np.array([float(row["active_z_mm"]) for row in layers])
    if not len(z) or not np.isfinite(z).all() or np.any(np.diff(z) <= 0):
        raise ValueError("Expected increasing ECAL active-layer z coordinates")

    raw = tree.arrays(library="ak")
    for field in raw.fields:
        if not ak.all(np.isfinite(raw[field])):
            raise ValueError(f"Non-finite values in {field}")
        if field.startswith("RAW_") and ak.any(raw[field] < 0):
            raise ValueError(f"Negative deposit in {field}")
    daughter_count = ak.num(raw.GEN_decay_pdgid)
    for component in ("E", "px", "py", "pz"):
        if ak.any(ak.num(raw[f"GEN_decay_{component}"]) != daughter_count):
            raise ValueError("Misaligned GEN decay vectors")
    if ak.any((raw.GEN_pdgid != 111) & (daughter_count != 0)):
        raise ValueError("Unexpected primary pi0 decay entries")
    if ak.any(raw.GEN_E < raw.GEN_kinetic_E):
        raise ValueError("Total energy below kinetic energy")

    events = {
        "run_id": ak.to_numpy(raw.run_id),
        "event_id": ak.to_numpy(raw.event_id),
        "gen_pdgid": ak.to_numpy(raw.GEN_pdgid),
        "gen_kinetic_energy_MeV": ak.to_numpy(raw.GEN_kinetic_E),
        "converter_edep_MeV": ak.to_numpy(raw.RAW_Converter_Energy),
        "absorber_edep_MeV": ak.to_numpy(raw.RAW_Absorber_Energy),
        "active_z_mm": z,
    }
    momentum = np.column_stack([ak.to_numpy(raw[f"GEN_p{axis}"]) for axis in "xyz"])
    magnitude = np.linalg.norm(momentum, axis=1)
    if np.any(magnitude == 0):
        raise ValueError("Cannot infer the beam direction for a primary at rest")
    for index, axis in enumerate("xyz"):
        events[f"gen_{axis}_mm"] = ak.to_numpy(raw[f"GEN_{axis}_init"])
        events[f"gen_dir_{axis}"] = momentum[:, index] / magnitude

    for layer in ACTIVE_LAYERS:
        values = raw[f"RAW_{layer.upper()}_Energy"]
        width = n_cells * len(z) if layer == "ecal" else n_cells
        if ak.any(ak.num(values) != width):
            raise ValueError(f"Expected {width} deposits per event in {layer}")
        if layer == "ecal":
            # The flat index is layer * n_cells + iy * nx + ix.
            planes = ak.unflatten(values, n_cells, axis=1)
            events["ecal_layers_MeV"] = ak.to_numpy(ak.sum(planes, axis=2))
            values = ak.sum(planes, axis=1)
        events[f"{layer}_edep_MeV"] = ak.to_numpy(values)
        events[f"{layer}_total_MeV"] = ak.to_numpy(ak.sum(values, axis=1))
    return events


def read_events(path, n_cells):
    cell_columns = [f"{layer}_edep_MeV" for layer in ACTIVE_LAYERS]
    required = [*ID_COLUMNS, *TRUTH_COLUMNS, *DEPOSIT_COLUMNS, *cell_columns]
    with path.open("rb") as source, uproot.open(source, use_threads=False) as root:
        tree = root["events"]
        if tree.num_entries == 0:
            raise ValueError("The events tree has no rows")
        if "RAW_ECAL_Energy" in tree:
            events = read_phase2(tree, n_cells, Path(path).with_name("layer_geometry.csv"))
        else:
            missing = set(required) - set(tree.keys())
            if missing:
                raise ValueError(f"Missing ROOT branches {', '.join(sorted(missing))}")
            events = tree.arrays(required, library="np", how=dict)

    n_events = len(events["event_id"])
    for name in ID_COLUMNS:
        values = events[name]
        if values.shape != (n_events,) or values.dtype.kind != "i":
            raise ValueError(f"{name} must contain one integer per event")
    for name in (*TRUTH_COLUMNS, *DEPOSIT_COLUMNS):
        values = events[name]
        if values.shape != (n_events,) or values.dtype.kind != "f" or values.itemsize != 8:
            raise ValueError(f"{name} must contain one double per event")
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{name} contains a non-finite value")
    for name in cell_columns:
        rows = events[name]
        # Uproot may expose vector branches as object arrays of per-event arrays.
        if len(rows) != n_events or any(np.shape(row) != (n_cells,) for row in rows):
            raise ValueError(f"{name} must have {n_cells} cells in every event")
        values = np.stack(rows)
        if values.dtype.kind != "f" or values.itemsize != 8 or not np.all(np.isfinite(values)):
            raise ValueError(f"{name} must contain finite doubles")
        events[name] = values

    for name in (*DEPOSIT_COLUMNS, *cell_columns, "gen_kinetic_energy_MeV"):
        if np.any(events[name] < 0):
            raise ValueError(f"{name} contains a negative energy")
    if "ecal_layers_MeV" not in events:
        # Phase 1 also stored independent scalar branches for these sums.
        for layer in ACTIVE_LAYERS:
            sums = events[f"{layer}_edep_MeV"].sum(axis=1)
            if not np.allclose(sums, events[f"{layer}_total_MeV"], rtol=1e-12, atol=1e-12):
                raise ValueError(f"{layer}: sum over cells differs from the recorded total")

    run_ids = events["run_id"]
    if np.any(run_ids < 0):
        raise ValueError("run_id contains a negative value")
    for run_id in np.unique(run_ids):
        event_ids = np.sort(events["event_id"][run_ids == run_id])
        if not np.array_equal(event_ids, np.arange(len(event_ids))):
            raise ValueError(f"Run {run_id} must contain one row per event ID starting from zero")
    return events


def check_truth(events, args):
    n_events = len(events["event_id"])
    if args.expect_events is not None and n_events != args.expect_events:
        raise ValueError(f"Found {n_events} events, expected {args.expect_events}")
    if args.expect_pdgid is not None and not np.all(events["gen_pdgid"] == args.expect_pdgid):
        raise ValueError(f"Generator PDG ID differs from {args.expect_pdgid}")

    positions = np.column_stack([events[name] for name in POSITION_COLUMNS])
    directions = np.column_stack([events[name] for name in DIRECTION_COLUMNS])
    if not np.allclose(np.linalg.norm(directions, axis=1), 1, rtol=0, atol=1e-12):
        raise ValueError("Generator direction must be a unit vector")
    expectations = (
        ("kinetic energy (MeV)", events["gen_kinetic_energy_MeV"], args.expect_energy),
        ("position (mm)", positions, args.expect_position),
        ("direction", directions, args.expect_direction),
    )
    for name, values, expected in expectations:
        if expected is not None and not np.allclose(values, expected, rtol=0, atol=1e-9):
            raise ValueError(f"Generator {name} differs from {expected}")


def plot_energy_distributions(events, path):
    figure, axes = plt.subplots(2, 3, figsize=(11, 6), layout="constrained")
    for axis, (name, label) in zip(axes.flat, DEPOSIT_COLUMNS.items()):
        energy = events[name]
        upper = energy.max() if np.any(energy > 0) else 1
        axis.hist(energy, bins=25, range=(0, upper), color="tab:blue")
        axis.set(title=label, xlabel="Energy deposit [MeV]", ylabel="Events")
    axes.flat[-1].set_visible(False)
    figure.savefig(path, dpi=160)
    plt.close(figure)


def plot_cell_maps(maps, geometry, title, energy_label, path):
    x_centers, y_centers, x_edges, y_edges = geometry
    figure, axes = plt.subplots(1, 3, figsize=(12, 4), layout="constrained")
    figure.suptitle(title)
    for axis, (layer, label) in zip(axes, ACTIVE_LAYERS.items()):
        # cell_id = iy * Nx + ix, so rows are y and columns are x.
        grid = maps[layer].reshape(y_centers.size, x_centers.size)
        image = axis.pcolormesh(
            x_edges, y_edges, grid, shading="flat", cmap="viridis",
            vmin=0, vmax=grid.max() if np.any(grid > 0) else 1,
            edgecolors="white", linewidth=0.25,
        )
        axis.set(
            title=label, xlabel="x [mm]", ylabel="y [mm]", aspect="equal",
            xticks=x_centers[::2] if len(x_centers) > 6 else x_centers,
            yticks=y_centers[::2] if len(y_centers) > 6 else y_centers,
        )
        figure.colorbar(image, ax=axis, label=energy_label)
    figure.savefig(path, dpi=160)
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root_file", type=Path)
    parser.add_argument("--mapping", type=Path, help="default: cell_geometry.csv beside the ROOT file")
    parser.add_argument("--output-dir", type=Path, help="default: <ROOT file stem>_plots beside the input")
    parser.add_argument("--event", type=int, default=0, help="zero-based ROOT row to plot (default: 0)")
    parser.add_argument("--expect-events", type=int)
    parser.add_argument("--expect-pdgid", type=int)
    parser.add_argument("--expect-energy", type=float, metavar="MEV")
    parser.add_argument("--expect-position", nargs=3, type=float, metavar=("X_MM", "Y_MM", "Z_MM"))
    parser.add_argument("--expect-direction", nargs=3, type=float, metavar=("DX", "DY", "DZ"))
    args = parser.parse_args()

    mapping = args.mapping or args.root_file.with_name("cell_geometry.csv")
    output_dir = args.output_dir or args.root_file.with_name(f"{args.root_file.stem}_plots")
    try:
        geometry = read_geometry(mapping)
        x_centers, y_centers, _, _ = geometry
        events = read_events(args.root_file, x_centers.size * y_centers.size)
        check_truth(events, args)
        n_events = len(events["event_id"])
        if not 0 <= args.event < n_events:
            raise ValueError(f"--event row must be between 0 and {n_events - 1}")
    except (OSError, KeyError, ValueError) as error:
        parser.exit(1, f"Validation failed: {error}\n")

    print(f"{args.root_file}: {n_events} validated events, {x_centers.size} x {y_centers.size} cells")
    total = np.zeros(n_events)
    for name, label in DEPOSIT_COLUMNS.items():
        deposits = events[name]
        total += deposits
        print(
            f"{label}: {np.count_nonzero(deposits)}/{n_events} nonzero, "
            f"mean {deposits.mean():.4g} MeV, std {deposits.std():.4g} MeV"
        )
    print(f"Events with zero energy in all five scored components: {np.count_nonzero(total == 0)}")

    output_dir.mkdir(parents=True, exist_ok=True)
    row = args.event
    run_id, event_id = events["run_id"][row], events["event_id"][row]
    selected = {layer: events[f"{layer}_edep_MeV"][row] for layer in ACTIVE_LAYERS}
    means = {layer: events[f"{layer}_edep_MeV"].mean(axis=0) for layer in ACTIVE_LAYERS}
    plot_energy_distributions(events, output_dir / "energy_distributions.png")
    plot_cell_maps(
        selected, geometry, f"Run {run_id}, event {event_id}",
        "Energy deposit [MeV]", output_dir / f"run{run_id}_event{event_id}_cell_maps.png",
    )
    plot_cell_maps(
        means, geometry, f"Cell means over {n_events} events",
        "Mean energy deposit [MeV/event]", output_dir / "mean_cell_maps.png",
    )
    print(f"Plots written to {output_dir}")


if __name__ == "__main__":
    main()
