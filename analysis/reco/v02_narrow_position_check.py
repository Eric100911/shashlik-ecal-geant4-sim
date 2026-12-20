"""Evaluate frozen v02 position calibrations on the narrow-beam photon scan."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from v02_calibration import predict


def run(cache, calibration, output):
    model = json.loads(calibration.read_text())
    with np.load(cache) as data:
        mask = (data["particle"] == "gamma") & (data["beam"] == "uniform_cone")
        energy = data["total_GeV"][mask]
        split = data["split"][mask]
        raw = data["raw_GeV"][mask]
        xy = data["xy_mm"][mask]
        outer = data["outer_fraction"][mask]
        truth = data["true_xy"][mask]
    measured = (raw > 0) & np.isfinite(xy).all(axis=1)
    predictions = {"raw": xy, "separate": np.full_like(xy, np.nan), "joint": np.full_like(xy, np.nan)}
    result = predict(model, raw[measured], xy[measured], outer[measured])
    for method in ("separate", "joint"):
        predictions[method][measured] = result[method][1]
    valid = measured & np.isfinite(truth).all(axis=1)
    for values in predictions.values():
        valid &= np.isfinite(values).all(axis=1)
    rows = []
    for group, selection in (("all", np.ones(len(raw), dtype=bool)), ("held_out", split == "test")):
        for nominal in ("all", *np.unique(energy)):
            cohort = selection if nominal == "all" else selection & (energy == nominal)
            tested = cohort & valid
            for name, positions in predictions.items():
                residual = positions[tested] - truth[tested]
                rows.append(dict(sample=group, nominal_GeV=nominal, method=name,
                                 events=int(cohort.sum()), common_valid=int(tested.sum()),
                                 bias_x_mm=residual[:, 0].mean(), bias_y_mm=residual[:, 1].mean(),
                                 rms_x_mm=np.sqrt(np.mean(residual[:, 0]**2)),
                                 rms_y_mm=np.sqrt(np.mean(residual[:, 1]**2)),
                                 pooled_rms_mm=np.sqrt(np.mean(residual**2))))
    output.mkdir(parents=True)
    with (output / "position_check.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained", sharey=True)
    for ax, group in zip(axes, ("all", "held_out")):
        for method in predictions:
            points = [row for row in rows if row["sample"] == group and row["method"] == method
                      and row["nominal_GeV"] != "all"]
            ax.plot([r["nominal_GeV"] for r in points], [r["pooled_rms_mm"] for r in points],
                    "o-", label=method)
        ax.set(xscale="log", xlabel="Nominal energy [GeV]",
               title="All narrow-beam photons" if group == "all" else "Narrow-beam held-out photons")
    axes[0].set_ylabel("Pooled position RMS [mm]")
    axes[0].legend()
    fig.savefig(output / "position_check.png", dpi=180)
    plt.close(fig)
    for row in rows:
        if row["nominal_GeV"] == "all":
            print(row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("calibration", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.cache, args.calibration, args.output)


if __name__ == "__main__":
    main()
