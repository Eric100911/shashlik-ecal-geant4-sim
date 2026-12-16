#!/usr/bin/env python3
"""Reconstruct and calibrate single-photon impact positions at the detector front."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt

if __package__:
    from .inspect_hits import read_events, read_geometry
    from .photon_energy import calibrate_energy, cluster_cells, fit_energy_scale, fit_peak, photon_runs
else:
    from inspect_hits import read_events, read_geometry
    from photon_energy import calibrate_energy, cluster_cells, fit_energy_scale, fit_peak, photon_runs

def position_basis(coordinate, pitch):
    phase = 2 * np.pi * coordinate / pitch
    return np.stack([np.ones_like(phase), coordinate / pitch, np.sin(phase),
                     np.sin(2 * phase)], axis=-1)


def calibrate_position(coordinate, pitch, coefficients):
    """Correct a centroid coordinate in mm using the fitted coefficients."""
    return coordinate + position_basis(coordinate, pitch) @ coefficients


def read_sample(path, energy, expected):
    x, y, x_edges, y_edges = read_geometry(path.with_name("cell_geometry.csv"))
    pitch = abs(x[1] - x[0])
    if not np.isclose(pitch, abs(y[1] - y[0])):
        raise ValueError(f"{path}: position calibration expects square cells")
    events = read_events(path, len(x) * len(y))
    if (len(events["event_id"]) != expected or expected != 2000
            or not np.all(events["gen_pdgid"] == 22)
            or not np.allclose(events["gen_kinetic_energy_MeV"], energy * 1000, rtol=0, atol=1e-6)
            or np.any(events["gen_dir_z"] <= 0)):
        raise ValueError(f"{path}: expected 2000 forward photons at {energy} GeV")

    _, deposits, neighbors = cluster_cells(events["ps_edep_MeV"], events["ecal_edep_MeV"], len(x), len(y))
    deposits = np.where(neighbors, deposits, 0)
    total = deposits.sum(axis=1)
    measured = total > 0
    centers = np.column_stack([np.tile(x, len(y)), np.repeat(y, len(x))])
    raw = np.divide(deposits @ centers, total[:, None], out=np.full((expected, 2), np.nan),
                    where=measured[:, None])
    distance = -events["gen_z_mm"] / events["gen_dir_z"]
    truth = np.column_stack([events[f"gen_{axis}_mm"] + distance * events[f"gen_dir_{axis}"]
                             for axis in "xy"])
    inside = ((truth[:, 0] >= min(x_edges)) & (truth[:, 0] <= max(x_edges))
              & (truth[:, 1] >= min(y_edges)) & (truth[:, 1] <= max(y_edges)))
    # Keep the split at event level, so the x and y coordinates stay together.
    train = measured & (np.arange(expected) % 2 == 0)
    test = measured & ~train
    if train.sum() < 4 or test.sum() < 2:
        raise ValueError(f"{path}: insufficient nonempty events for calibration and evaluation")
    stats = dict(
        true_GeV=energy, events=expected, truth_inside=int(inside.sum()),
        nonempty=int(measured.sum()), inside_nonempty=int((inside & measured).sum()),
        train=int(train.sum()), test=int(test.sum()), pitch_mm=pitch,
    )
    return stats, raw, truth, total / 1000, train, test, measured


def joint_basis(coordinate, cluster_gev, model):
    scale = model["energy_scale"]
    reco = calibrate_energy(cluster_gev, scale["slope"], scale["intercept_GeV"])
    low, high = model["reco_energy_range_GeV"]
    log_reco = np.log(np.clip(reco, low, high))
    log_low, log_high = np.log([low, high])
    t = 2 * (log_reco - log_low) / (log_high - log_low) - 1
    basis = position_basis(coordinate, model["pitch_mm"])
    return np.concatenate([basis, basis * t[:, None, None], basis * t[:, None, None]**2], axis=-1)


def calibrate_joint_position(coordinate, cluster_gev, model):
    """Correct (events, 2) centroids with the shared model and cluster GeV."""
    return coordinate + joint_basis(coordinate, cluster_gev, model) @ model["coefficients"]


def fit_joint(samples):
    peaks = [fit_peak(cluster[train]) for _, _, _, cluster, train, _, _ in samples]
    scale = fit_energy_scale(peaks)
    cluster = np.concatenate([cluster[train] for _, _, _, cluster, train, _, _ in samples])
    raw = np.concatenate([raw[train] for _, raw, _, _, train, _, _ in samples])
    truth = np.concatenate([truth[train] for _, _, truth, _, train, _, _ in samples])
    reco = calibrate_energy(cluster, scale["slope"], scale["intercept_GeV"])
    low = reco[reco > 0].min()
    model = dict(energy_scale=scale, pitch_mm=samples[0][0]["pitch_mm"],
                 reco_energy_range_GeV=[low, reco.max()])
    design = joint_basis(raw, cluster, model)
    model["coefficients"] = np.linalg.lstsq(design.reshape(-1, design.shape[-1]),
                                            (truth - raw).ravel(), rcond=None)[0].tolist()
    return model


def evaluate_sample(sample, joint_model):
    stats, raw, truth, cluster, train, test, _ = sample
    pitch = stats["pitch_mm"]
    coefficients = np.linalg.lstsq(position_basis(raw[train].ravel(), pitch),
                                    (truth[train] - raw[train]).ravel(), rcond=None)[0]
    known_energy = calibrate_position(raw[test], pitch, coefficients)
    corrected = known_energy
    if joint_model is not None:
        corrected = calibrate_joint_position(raw[test], cluster[test], joint_model)
    else:
        stats["coefficients"] = coefficients.tolist()
    residuals = [("raw", raw[test] - truth[test]), ("calibrated", corrected - truth[test])]
    if joint_model is not None:
        residuals.append(("known_energy", known_energy - truth[test]))
    for label, residual in residuals:
        for i, axis in enumerate("xy"):
            stats[f"{label}_{axis}_bias_mm"] = float(residual[:, i].mean())
            stats[f"{label}_{axis}_rms_mm"] = float(np.sqrt(np.mean(residual[:, i]**2)))
            stats[f"{label}_{axis}_sigma_mm"] = float(residual[:, i].std(ddof=1))
    return stats, (raw[test], truth[test], corrected)


def plot_position(output, rows, example, joint):
    energy = [row["true_GeV"] for row in rows]
    fig, ax = plt.subplots(figsize=(7, 4), layout="constrained")
    for axis, color in zip("xy", ("#09689c", "#c14d18")):
        series = [("raw", "--", "Raw"), ("calibrated", "-", "Reco-energy model" if joint else "Calibrated")]
        if joint:
            series.append(("known_energy", ":", "Known-energy reference"))
        for key, style, label in series:
            ax.plot(energy, [row[f"{key}_{axis}_rms_mm"] for row in rows], style,
                    marker="o", color=color, label=f"{label} {axis}")
    ax.set(xscale="log", xlabel="True photon energy [GeV]", ylabel="Test residual RMS [mm]")
    ax.legend()
    fig.savefig(output / "position_resolution.png", dpi=180)
    plt.close(fig)

    raw, truth, corrected = example
    fig, axes = plt.subplots(2, 2, figsize=(9, 6), layout="constrained")
    for i, axis in enumerate("xy"):
        axes[0, i].hist2d(raw[:, i], truth[:, i], bins=35, cmap="Blues")
        axes[0, i].set(xlabel=f"Raw {axis} [mm]", ylabel=f"True {axis} at front [mm]")
        before = raw[:, i] - truth[:, i]
        after = corrected[:, i] - truth[:, i]
        bins = np.histogram_bin_edges(np.r_[before, after], bins=55)
        axes[1, i].hist(before, bins=bins, histtype="step", label="Raw")
        axes[1, i].hist(after, bins=bins, histtype="step", label="Calibrated")
        axes[1, i].set(xlabel=f"{axis} residual [mm]", ylabel="Test events")
        axes[1, i].legend()
    fig.suptitle("50 GeV photon position")
    fig.savefig(output / "position_50gev.png", dpi=180)
    plt.close(fig)


def plot_distributions(output, distributions):
    fig, axes = plt.subplots(2, 4, figsize=(12, 6), layout="constrained", sharex=True)
    for ax, (energy, (raw, truth)) in zip(axes.flat, distributions.items()):
        bins = np.linspace(min(raw.min(), truth.min()), max(raw.max(), truth.max()), 41)
        for i, (axis, color) in enumerate(zip("xy", ("#09689c", "#c14d18"))):
            ax.hist(raw[:, i], bins=bins, histtype="step", color=color, label=f"Reco {axis}")
            ax.hist(truth[:, i], bins=bins, histtype="step", color=color, linestyle="--",
                    label=f"True {axis}")
        ax.set(title=f"{energy} GeV", xlabel="Position at front [mm]", ylabel="Events")
    axes.flat[0].legend(fontsize=7, ncol=2)
    fig.savefig(output / "position_distributions.png", dpi=180)
    plt.close(fig)

    raw = np.concatenate([pair[0] for pair in distributions.values()])
    truth = np.concatenate([pair[1] for pair in distributions.values()])
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained", sharex=True, sharey=True)
    bins = np.linspace(min(raw.min(), truth.min()), max(raw.max(), truth.max()), 71)
    for i, (ax, axis) in enumerate(zip(axes, "xy")):
        ax.hist(raw[:, i], bins=bins, histtype="step", color="#09689c", label="Raw centroid")
        ax.hist(truth[:, i], bins=bins, histtype="step", color="#c14d18", linestyle="--",
                label="True impact")
        rms = np.sqrt(np.mean((raw[:, i] - truth[:, i])**2))
        ax.set(title=f"{axis} residual RMS = {rms:.2f} mm", xlabel=f"{axis} at detector front [mm]")
        ax.legend()
    axes[0].set_ylabel("Events")
    fig.suptitle(f"All photon energies combined · {len(raw):,} events")
    fig.savefig(output / "position_distribution_all.png", dpi=180)
    plt.close(fig)


def plot_calibrated_distributions(output, samples):
    def draw(ax, sample, axis):
        for values, label, color, style in zip(
            sample, ("Raw centroid", "True impact", "Calibrated"),
            ("#09689c", "#333333", "#c14d18"), ("-", "--", "-")
        ):
            ax.hist(values[:, axis], bins=bins, histtype="step", color=color,
                    linestyle=style, label=label)

    combined = tuple(np.concatenate(parts) for parts in zip(*samples.values()))
    bins = np.linspace(min(values.min() for values in combined),
                       max(values.max() for values in combined), 71)

    fig, axes = plt.subplots(4, 4, figsize=(12, 8), layout="constrained", sharex=True)
    for index, (energy, sample) in enumerate(samples.items()):
        block, col = divmod(index, 4)
        for i, axis in enumerate("xy"):
            ax = axes[2 * block + i, col]
            draw(ax, sample, i)
            ax.set_title(f"{energy} GeV · {axis}", fontsize=10)
    fig.supxlabel("Position at detector front [mm]")
    fig.supylabel("Test events")
    fig.suptitle("Photon position by energy · held-out events")
    axes[0, 0].legend(fontsize=7)
    fig.savefig(output / "position_calibrated_distributions.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained", sharex=True, sharey=True)
    raw, truth, corrected = combined
    for i, (ax, axis) in enumerate(zip(axes, "xy")):
        draw(ax, combined, i)
        before = np.sqrt(np.mean((raw[:, i] - truth[:, i])**2))
        after = np.sqrt(np.mean((corrected[:, i] - truth[:, i])**2))
        ax.set(title=f"{axis} residual RMS: {before:.2f} → {after:.2f} mm",
               xlabel=f"{axis} at detector front [mm]")
    axes[0].set_ylabel("Test events")
    axes[0].legend()
    fig.suptitle(f"All photon energies combined · {len(raw):,} held-out events")
    fig.savefig(output / "position_calibrated_distribution_all.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="production manifest.csv")
    parser.add_argument("--mode", choices=("per-energy", "reco-energy"), default="per-energy")
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    joint = args.mode == "reco-energy"
    output = args.output_dir or Path("output/photon_position_reco_energy" if joint else "output/photon_position")
    samples = [read_sample(path, energy, count)
               for energy, (path, count) in photon_runs(args.manifest).items()]
    joint_model = fit_joint(samples) if joint else None
    rows = []
    distributions = {}
    test_distributions = {}
    for data in samples:
        stats, sample = evaluate_sample(data, joint_model)
        _, raw, truth, _, _, _, measured = data
        energy, count = stats["true_GeV"], stats["events"]
        distributions[energy] = raw[measured], truth[measured]
        test_distributions[energy] = sample
        rows.append(stats)
        if energy == 50:
            example = sample
        print(f"{energy:3} GeV: {stats['truth_inside']}/{count} truth impacts inside, "
              f"{stats['nonempty']}/{count} nonempty clusters, test RMS x/y "
              f"{stats['raw_x_rms_mm']:.2f}/{stats['raw_y_rms_mm']:.2f} → "
              f"{stats['calibrated_x_rms_mm']:.2f}/{stats['calibrated_y_rms_mm']:.2f} mm")
    output.mkdir(parents=True, exist_ok=True)
    fields = [key for key in rows[0] if key != "coefficients"]
    with (output / "photon_position_scan.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    result = dict(model=joint_model, points=rows) if joint else rows
    (output / "photon_position_fit.json").write_text(json.dumps(result, indent=2) + "\n")
    plot_position(output, rows, example, joint)
    plot_distributions(output, distributions)
    plot_calibrated_distributions(output, test_distributions)


if __name__ == "__main__":
    main()
