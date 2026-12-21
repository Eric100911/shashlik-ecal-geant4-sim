"""Compare raw and calibrated positions on the v02 held-out wide-beam photons."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from tower_inputs import OUTPUT


def plot_comparison(pairs, output):
    with pairs.open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream)
                if row["inside"] == "True" and row["has_cluster"] == "True"]
    fields = ("true", "raw", "separate", "joint")
    xy = {field: np.array([[float(row[f"{field}_{axis}_mm"]) for axis in "xy"] for row in rows])
          for field in fields}
    if not rows or not all(np.isfinite(values).all() for values in xy.values()):
        raise ValueError("Expected finite positions for accepted held-out photons")
    methods = (
        ("raw", "Raw centroid", "#536886"),
        ("separate", "Separate calibration", "#087f8c"),
        ("joint", "Joint calibration", "#c34c32"),
    )
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained", sharey="row")
    position_limit = 10 * np.ceil(max(np.abs(values).max() for values in xy.values()) / 10)
    position_bins = np.linspace(-position_limit, position_limit, 65)
    residuals = {field: xy[field] - xy["true"] for field, _, _ in methods}
    residual_limit = 5 * np.ceil(max(np.abs(values).max() for values in residuals.values()) / 5)
    residual_bins = np.linspace(-residual_limit, residual_limit, 85)
    for i, axis in enumerate("xy"):
        top, bottom = axes[:, i]
        top.hist(xy["true"][:, i], bins=position_bins, histtype="step", color=".2",
                 linestyle="--", label="True impact")
        for field, label, color in methods:
            top.hist(xy[field][:, i], bins=position_bins, histtype="step", color=color, label=label)
            error = residuals[field][:, i]
            rmse = np.sqrt(np.mean(error**2))
            bottom.hist(error, bins=residual_bins, histtype="step", color=color,
                        label=f"{label} · {rmse:.2f} mm RMS")
        top.set(xlabel=f"{axis} at detector front [mm]")
        bottom.set(xlabel=f"{axis} residual (reconstructed − true) [mm]")
        bottom.axvline(0, color=".35", linestyle=":", linewidth=1)
        bottom.legend(fontsize=8)
    axes[0, 0].legend(fontsize=8)
    axes[0, 0].set_ylabel("Test events / bin")
    axes[1, 0].set_ylabel("Test events / bin")
    fig.suptitle(f"v02 position calibration · {len(rows):,} held-out photons with clusters")
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=OUTPUT / "position_pairs.csv")
    parser.add_argument("--output", type=Path, default=OUTPUT / "figures/position_before_after.png")
    args = parser.parse_args()
    plot_comparison(args.input, args.output)


if __name__ == "__main__":
    main()
