#!/usr/bin/env python3
"""Compare Phase 2 single-electron and single-photon shower profiles."""

import argparse
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LogNorm

# Shared uproot/Awkward reader validates the two maps and projects [layer, iy, ix].
from inspect_hits import read_events, read_geometry

PARTICLES = {11: "Electron", 22: "Photon"}
COLOURS = {"Electron": "#09689c", "Photon": "#c14d18"}


def read_sample(path, pdg):
    geometry = read_geometry(path.with_name("cell_geometry.csv"))
    x, y, _, _ = geometry
    events = read_events(path, len(x) * len(y))
    if "ecal_layers_MeV" not in events or not np.all(events["gen_pdgid"] == pdg):
        raise ValueError(f"{path}: expected a Phase 2 {PARTICLES[pdg]} sample")
    return geometry, events


def longitudinal(samples, title, output):
    fig, (profile, cumulative) = plt.subplots(
        2, 1, figsize=(9, 6.6), sharex=True, height_ratios=[2.2, 1], layout="constrained"
    )
    fig.suptitle("ECAL longitudinal development\n" + title, fontsize=14)
    for label, events in samples.items():
        z = events["active_z_mm"]
        layers = events["ecal_layers_MeV"]
        mean = layers.mean(axis=0)
        total = mean.sum()
        if total <= 0:
            raise ValueError(f"{label}: empty ECAL profile")
        colour = COLOURS[label]
        profile.plot(z, mean, ".-", lw=1.8, ms=4, color=colour, label=label)
        if len(layers) > 1:
            error = layers.std(axis=0, ddof=1) / np.sqrt(len(layers))
            profile.fill_between(z, mean - error, mean + error, color=colour, alpha=0.17)
        cumulative.plot(z, 100 * mean.cumsum() / total, color=colour, lw=1.8)
        peak = mean.argmax()
        transverse = events["ecal_edep_MeV"].mean(axis=0)
        cell = transverse.argmax()
        print(f"{label} ({len(layers)} events): mean active ECAL deposit {total:.3f} MeV, "
              f"peak layer {peak} at z={z[peak]:g} mm ({mean[peak]:.3f} MeV), "
              f"energy-weighted mean z={np.average(z, weights=mean):.2f} mm, "
              f"largest mean cell {cell} ({transverse[cell] / total:.2%} of active deposit)")
    profile.legend(frameon=False)
    profile.set(ylabel="Mean active deposit [MeV / layer]", ylim=(0, None))
    profile.text(0.98, 0.72, "Bands show ±1 standard error", transform=profile.transAxes,
                 ha="right", color="#4d5965", fontsize=9)
    cumulative.set(xlabel="Active layer centre z [mm]  ·  detector front at z = 0",
                   ylabel="Cumulative share [%]", ylim=(0, 103))
    for axis in (profile, cumulative):
        axis.margins(x=0.01)
        axis.grid(axis="y", alpha=0.23)
        axis.spines[["top", "right"]].set_visible(False)
    fig.savefig(output / "longitudinal.png", dpi=180)
    plt.close(fig)


def transverse(samples, geometry, title, output):
    x, y, x_edges, y_edges = geometry
    fig, axes = plt.subplots(2, 3, figsize=(11, 8.2), layout="constrained", sharex=True, sharey=True)
    fig.suptitle("Transverse energy deposits\n" + title, fontsize=14)
    fig.supxlabel("Grey cells have zero deposit. Each column shares a logarithmic scale.",
                  fontsize=10, color="#4d5965")
    cmap = plt.get_cmap("magma").with_extremes(bad="#e9edf1")
    for col, (layer, name) in enumerate([("spd", "SPD"), ("ps", "PS"), ("ecal", "ECAL · all active layers")]):
        maps = [event[f"{layer}_edep_MeV"].mean(axis=0).reshape(len(y), len(x))
                for event in samples.values()]
        # Use the same colour scale for both particles in each detector.
        maximum = max(m.max() for m in maps)
        norm = LogNorm(vmin=maximum * 1e-5, vmax=maximum) if maximum else None
        for row, (label, grid) in enumerate(zip(samples, maps)):
            axis = axes[row, col]
            image = axis.pcolormesh(x_edges, y_edges, np.ma.masked_equal(grid, 0),
                                    cmap=cmap, norm=norm, edgecolors="white", linewidth=0.35)
            axis.set(aspect="equal", xticks=x_edges[1::2], yticks=y_edges[1::2])
            axis.tick_params(labelsize=8)
            if row == 0:
                axis.set_title(name, fontsize=12)
            else:
                axis.set_xlabel("x [mm]")
            if col == 0:
                axis.set_ylabel(f"{label}\ny [mm]")
        fig.colorbar(image, ax=axes[:, col], location="bottom", pad=0.03,
                     label="Mean deposit [MeV / cell / event]")
    fig.savefig(output / "transverse.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("electron", type=Path)
    parser.add_argument("gamma", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    geometry, electron = read_sample(args.electron, 11)
    other_geometry, gamma = read_sample(args.gamma, 22)
    if any(not np.array_equal(a, b) for a, b in zip(geometry, other_geometry)):
        parser.error("The two transverse geometries differ")
    if not np.array_equal(electron["active_z_mm"], gamma["active_z_mm"]):
        parser.error("The two longitudinal geometries differ")
    samples = {"Electron": electron, "Photon": gamma}
    for name in ("gen_kinetic_energy_MeV", "gen_x_mm", "gen_y_mm", "gen_z_mm",
                 "gen_dir_x", "gen_dir_y", "gen_dir_z"):
        if any(not np.allclose(sample[name], electron[name][0], rtol=0, atol=1e-9)
               for sample in samples.values()):
            parser.error(f"Expected identical fixed beam settings for {name}")
    energy = electron["gen_kinetic_energy_MeV"][0] / 1000
    title = f"{energy:g} GeV kinetic energy  ·  {len(electron['event_id'])} electrons  ·  {len(gamma['event_id'])} photons"
    output = args.output_dir or args.electron.parent / "profiles"
    output.mkdir(parents=True, exist_ok=True)
    longitudinal(samples, title, output)
    transverse(samples, geometry, title, output)


if __name__ == "__main__":
    main()
