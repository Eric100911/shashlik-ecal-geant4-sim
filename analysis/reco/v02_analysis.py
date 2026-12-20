"""Validate v02 2D calibrations and compare pi0 masses on fixed candidates."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from energy_fit import core
from energy_inputs import ENERGIES
from pi0_clusters import DISTANCE, HALF, PITCH, THRESHOLD
from pi0_mass import estimate, mass
from v02_calibration import fit, predict
from v02_inputs import OUTPUT, TAG


FIGURES = Path("docs/reco/figures/v02")
LABELS = {"energy_only": "Energy only", "separate": "Separate E and position",
          "joint": "Joint E and position"}
COLORS = {"energy_only": "#536886", "separate": "#087f8c", "joint": "#c34c32"}
REFERENCE = 134.9768  # MeV


def evaluate(model, data, use):
    return predict(model, *(data[key][use] for key in ("raw_GeV", "xy_mm", "outer_fraction")))


def write_csv(path, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def signed_radial(residuals, truth):
    axis = abs(truth).argmax(axis=-1)
    row = np.arange(len(axis))
    return residuals[row, axis] * np.sign(truth[row, axis])


def save_figure(fig, path):
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)


def raw_position_plot(truth, xy, energy, path):
    energies = np.unique(energy)
    fig, axes = plt.subplots(len(energies), 2, figsize=(8, 3.1*len(energies)),
                             sharex=True, sharey=True, squeeze=False, layout="constrained")
    for e, row in zip(energies, axes):
        use = energy == e
        edge = (abs(truth[use]) > HALF-PITCH).any(axis=1)
        for coordinate, ax in enumerate(row):
            ax.plot([-205, 205], [-205, 205], color="#536886", ls="--", lw=1, zorder=1)
            ax.scatter(truth[use, coordinate][~edge], xy[use, coordinate][~edge],
                       s=8, alpha=.45, color="#087f8c", label="Interior")
            ax.scatter(truth[use, coordinate][edge], xy[use, coordinate][edge],
                       s=9, alpha=.55, color="#c34c32", label="Edge or corner")
            for bound in (-181.8, 181.8):
                ax.axhline(bound, color="#bbc6ce", lw=.8, ls=":")
            ax.set(xlim=(-207, 207), ylim=(-207, 207), aspect="equal",
                   title=f"{e} GeV   {'xy'[coordinate]} coordinate   N={use.sum()}")
            ax.grid(alpha=.14)
        row[0].set_ylabel("Raw energy centroid [mm]")
    axes[0, 1].legend(frameon=False, loc="upper left", fontsize=8)
    for ax in axes[-1]:
        ax.set_xlabel("True impact at front face [mm]")
    save_figure(fig, path)


def position_xy_plot(truth, predictions, energy, path):
    use = energy == 5
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), layout="constrained", sharex=True, sharey=True)
    values = (truth, predictions["energy_only"][1], predictions["joint"][1])
    titles = ("True front-face impact", "Raw energy centroid", "Joint position estimate")
    edge = (abs(truth[use]) > HALF-PITCH).any(axis=1)
    for ax, xy, title in zip(axes, values, titles):
        for line in np.linspace(-HALF, HALF, 11):
            ax.axhline(line, lw=.6, color="#dce3e7", zorder=1)
            ax.axvline(line, lw=.6, color="#dce3e7", zorder=1)
        ax.scatter(*xy[use][~edge].T, s=10, alpha=.46, color="#087f8c")
        ax.scatter(*xy[use][edge].T, s=11, alpha=.60, color="#c34c32")
        ax.set(xlim=(-210, 210), ylim=(-210, 210), aspect="equal", title=title, xlabel="x [mm]")
    axes[0].set_ylabel("y [mm]")
    fig.suptitle(f"5 GeV fixed-vertex photons   {use.sum()} held-out events with a cluster")
    save_figure(fig, path)


def behavior_plot(truth, energy, predictions, path):
    distance = HALF - abs(truth).max(axis=1)
    bins = np.array([0, 10, 20, 30, 40.4, 60, 90, 125, 165, HALF])
    fig, axes = plt.subplots(1, 2, figsize=(10.7, 4), layout="constrained")
    for method, (reco_energy, xy) in predictions.items():
        for ax, residual in zip(axes, (signed_radial(xy-truth, truth), 100*(reco_energy/energy-1))):
            center, median = [], []
            for lo, hi in zip(bins[:-1], bins[1:]):
                use = (distance >= lo) & (distance < hi)
                if use.any():
                    center.append(distance[use].mean())
                    median.append(np.median(residual[use]))
            ax.plot(center, median, marker="o", ms=4, label=LABELS[method], color=COLORS[method])
    for ax, ylabel in zip(axes, ("Median outward position error [mm]", "Median energy error [%]")):
        ax.axhline(0, color="#637489", lw=1, ls="--")
        ax.axvline(PITCH, color="#bbc6ce", lw=1, ls=":")
        ax.set(xlabel="True distance to nearest edge [mm]", ylabel=ylabel)
        ax.grid(alpha=.16)
    axes[1].legend(frameon=False)
    save_figure(fig, path)


def photon_results(model, data, output, figures):
    test = ((data["particle"] == "gamma") & (data["beam"] == "wideCone60mrad") & (data["split"] == "test"))
    inside = (abs(data["true_xy"]) <= HALF).all(axis=1)
    measured = data["raw_GeV"] > 0
    complete = test & inside
    incident = data["true_xy"][complete]
    true_energy = data["total_GeV"][complete]
    valid = measured[complete]
    truth = incident[valid]
    energy = true_energy[valid]
    predictions = evaluate(model, data, complete & measured)
    edge_axes = (abs(incident) > HALF-PITCH).sum(axis=1)
    regions = {"all": np.ones(len(incident), dtype=bool), "interior": edge_axes == 0,
               "edge": edge_axes == 1, "corner": edge_axes == 2}
    rows = []
    for energy_cut in ["all", *np.unique(true_energy)]:
        selected = np.ones(len(incident), dtype=bool) if energy_cut == "all" else true_energy == energy_cut
        for region, mask in regions.items():
            group = selected & mask
            good = group[valid]
            n = int(good.sum())
            for method, (reco_energy, xy) in predictions.items():
                if not n:
                    continue
                error_xy = xy[good]-truth[good]
                energy_error = 100*(reco_energy[good]/energy[good]-1)
                med, w68 = estimate(energy_error)
                rows.append(dict(true_GeV=energy_cut, region=region, method=method,
                                 incident=int(group.sum()), measured=n, missing=int(group.sum())-n,
                                 bias_x_mm=error_xy[:, 0].mean(), bias_y_mm=error_xy[:, 1].mean(),
                                 outward_bias_mm=signed_radial(error_xy, truth[good]).mean(),
                                 rmse_mm=np.sqrt(np.mean(error_xy**2)), energy_median_error_pct=med,
                                 energy_w68_pct=w68, energy_rmse_pct=np.sqrt(np.mean(energy_error**2))))
    write_csv(output / "photon_validation.csv", rows)

    narrow = ((data["particle"] == "gamma") & (data["beam"] == "uniform_cone")
              & (data["split"] == "test") & measured)
    narrow_rows = []
    for e in ENERGIES:
        use = narrow & (data["total_GeV"] == e)
        for method, (reco_energy, _) in evaluate(model, data, use).items():
            mu, sigma, kept = core(reco_energy)
            narrow_rows.append(dict(true_GeV=e, method=method, measured=int(use.sum()), peak_GeV=mu,
                                    core_count=kept, bias_pct=100*(mu/e-1), resolution_pct=100*sigma/mu))
    write_csv(output / "narrow_energy_validation.csv", narrow_rows)

    file_name, run, event = (data[key][test] for key in ("file_name", "run_id", "event_id"))
    true = data["true_xy"][test]
    raw = data["xy_mm"][test]
    keeps = inside[test] & measured[test]
    estimate_xy = {key: np.full_like(raw, np.nan) for key in ("separate", "joint")}
    for key, xy in estimate_xy.items():
        xy[keeps] = predictions[key][1]
    with (output / "position_pairs.csv").open("w", newline="") as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(("file", "run_id", "event_id", "true_GeV", "inside", "has_cluster",
                         "raw_GeV", "true_x_mm", "true_y_mm", "raw_x_mm", "raw_y_mm",
                         "separate_x_mm", "separate_y_mm", "joint_x_mm", "joint_y_mm"))
        writer.writerows((f, r, i, e, a, b, w, *t, *u, *s, *j) for f, r, i, e, a, b, w, t, u, s, j in zip(
            file_name, run, event, data["total_GeV"][test], inside[test], measured[test], data["raw_GeV"][test],
            true, raw, estimate_xy["separate"], estimate_xy["joint"]))

    raw_position_plot(truth, predictions["energy_only"][1], energy, figures / "position_truth_vs_centroid.png")
    position_xy_plot(truth, predictions, energy, figures / "position_xy.png")
    behavior_plot(truth, energy, predictions, figures / "position_energy_residuals.png")
    return dict(wide_test=int(test.sum()), inside=int(complete.sum()), measured=int(valid.sum()),
                validation=[row for row in rows if row["true_GeV"] == "all"])


def direction(xy):
    rays = np.concatenate((xy / DISTANCE, np.ones_like(xy[..., :1])), axis=-1)
    return rays / np.linalg.norm(rays, axis=-1, keepdims=True)


def pi0_results(model, data, output, figures):
    raw_selected = data["selected"]
    initial = evaluate(model, data, raw_selected)
    validity = {key: ((np.isfinite(e) & (e > 0)).all(axis=1)
                      & np.isfinite(xy).all(axis=(1, 2))) for key, (e, xy) in initial.items()}
    common = np.logical_and.reduce(list(validity.values()))
    use = raw_selected.copy()
    use[raw_selected] = common
    if not use.any():
        raise ValueError("No common valid diphoton candidates")
    true_xy, raw_xy = data["true_xy"][use], data["xy_mm"][use]
    truth_energy = data["true_energy"][use]
    truth_mass = mass(truth_energy, data["true_p"][use] / truth_energy[..., None])
    np.testing.assert_allclose(truth_mass, REFERENCE, atol=1e-3)
    inside = data["inside"].all(axis=1)
    d = np.linalg.norm(raw_xy[:, :, None]-true_xy[:, None, :], axis=-1)
    straight = np.maximum(d[:, 0, 0], d[:, 1, 1])
    swapped = np.maximum(d[:, 0, 1], d[:, 1, 0])
    worst = np.minimum(straight, swapped)
    matched = inside[use] & (worst < PITCH)
    outer = (abs(true_xy) > HALF-PITCH).any(axis=(1, 2))
    groups = {"all": np.ones(use.sum(), dtype=bool), "matched": matched,
              "interior": matched & ~outer, "edge_or_corner": matched & outer,
              "soft_below_2_GeV": matched & (truth_energy.min(axis=1) < 2000)}
    predictions = evaluate(model, data, use)
    masses = {key: mass(1000*energy, direction(xy)) for key, (energy, xy) in predictions.items()}
    if any(not np.isfinite(values).all() for values in masses.values()):
        raise ValueError("Non-finite mass among selected candidates")
    rows = []
    for group, mask in groups.items():
        for method, values in masses.items():
            if mask.any():
                median, w68 = estimate(values[mask])
                rows.append(dict(region=group, method=method, candidates=int(mask.sum()),
                                 median_MeV=median, bias_MeV=median-REFERENCE, w68_MeV=w68))
    write_csv(output / "pi0_comparison.csv", rows)

    # Freeze the assignment from the raw centroids for all truth diagnostics.
    order = np.where((straight <= swapped)[:, None], [0, 1], [1, 0])
    cluster_truth_energy = np.take_along_axis(truth_energy, order, axis=1) / 1000
    cluster_truth_xy = true_xy[np.arange(len(order))[:, None], order]
    edge_cluster = (abs(cluster_truth_xy) > HALF-PITCH).any(axis=-1)
    matched_clusters = np.broadcast_to(matched[:, None], edge_cluster.shape)
    edge_matched = matched_clusters & edge_cluster
    diagnostics = []
    for group, mask in {"interior": matched_clusters & ~edge_cluster,
                        "edge_or_corner": edge_matched,
                        "edge_below_1_GeV": edge_matched & (cluster_truth_energy < 1),
                        "edge_1_to_2_GeV": edge_matched & (cluster_truth_energy >= 1) & (cluster_truth_energy < 2)}.items():
        if not mask.any():
            continue
        for method, (energy, xy) in predictions.items():
            med, width = estimate(100*(energy[mask]/cluster_truth_energy[mask]-1))
            diagnostics.append(dict(region=group, method=method, clusters=int(mask.sum()),
                                    energy_median_error_pct=med, energy_w68_pct=width,
                                    position_rmse_mm=np.sqrt(np.mean((xy[mask]-cluster_truth_xy[mask])**2))))
    write_csv(output / "pi0_photon_diagnostics.csv", diagnostics)

    # Hold one leg of the joint correction fixed to show its separate contribution.
    separate_energy, separate_xy = predictions["separate"]
    joint_energy, joint_xy = predictions["joint"]
    ablation = {"joint_energy_only": estimate(mass(1000*joint_energy, direction(separate_xy))).tolist(),
                "joint_position_only": estimate(mass(1000*separate_energy, direction(joint_xy))).tolist()}
    combined = np.stack(list(masses.values()))
    rng = np.random.default_rng(20261215)
    draws = np.array([estimate(combined[:, rng.integers(combined.shape[1], size=combined.shape[1])])
                      for _ in range(500)])
    diffs = estimate(combined)[2]-estimate(combined)[1]
    diff_err = (draws[:, 2]-draws[:, 1]).std(axis=0, ddof=1)
    nearest_range = model["energy_range_GeV"]
    baseline_energies = predictions["separate"][0]
    outcomes = {key: data[key] for key in ("file_name", "run_id", "event_id", "selected")}
    outcomes.update(inside=inside, valid_all=use, matched=np.zeros(len(inside), dtype=bool))
    outcomes["matched"][use] = matched
    for key in LABELS:
        outcomes[f"mass_{key}_MeV"] = np.full(len(use), np.nan)
        outcomes[f"mass_{key}_MeV"][use] = masses[key]
        energy, xy = predictions[key]
        outcomes[f"energy_{key}_GeV"] = np.full((len(use), 2), np.nan)
        outcomes[f"energy_{key}_GeV"][use] = energy
        outcomes[f"xy_{key}_mm"] = np.full((len(use), 2, 2), np.nan)
        outcomes[f"xy_{key}_mm"][use] = xy
    np.savez_compressed(output / "pi0_masses.npz", **outcomes)
    plot_masses(masses, rows, figures / "pi0_mass_comparison.png")
    return dict(generated=len(use), geometrically_inside=int(inside.sum()), selected=int(raw_selected.sum()), common_valid=int(use.sum()),
                valid_by_method={key: int(mask.sum()) for key, mask in validity.items()},
                selected_inside=int((use & inside).sum()), matched=int(matched.sum()),
                below_joint_energy_range=int((baseline_energies < nearest_range[0]).any(axis=1).sum()),
                above_joint_energy_range=int((baseline_energies > nearest_range[1]).any(axis=1).sum()),
                joint_minus_separate_MeV=diffs.tolist(), joint_minus_separate_bootstrap_std_MeV=diff_err.tolist(),
                ablations_median_w68_MeV=ablation, comparison=rows, photon_diagnostics=diagnostics)


def plot_masses(masses, rows, path):
    fig, (ax, ab) = plt.subplots(1, 2, figsize=(11.3, 4.45), layout="constrained",
                                 gridspec_kw={"width_ratios": [1.55, 1]})
    maximum = max(values.max() for values in masses.values())
    bins = np.arange(0, maximum + 1.5, 1.5)
    for method, values in masses.items():
        ax.hist(values, bins=bins, weights=np.full(len(values), 1/len(values)),
                histtype="step", lw=1.55, color=COLORS[method], label=LABELS[method])
    ax.axvline(REFERENCE, color="#637489", lw=1, ls="--")
    ax.set(xlabel="Diphoton mass [MeV]", ylabel="Fraction per 1.5 MeV", title="Same candidates and fixed selection")
    ax.legend(frameon=False, fontsize=9)
    for row in rows:
        if row["region"] in ("all", "edge_or_corner"):
            ab.scatter(row["bias_MeV"], row["w68_MeV"], s=46, color=COLORS[row["method"]],
                       marker="o" if row["region"] == "all" else "s")
    for marker, label in (("o", "All candidates"), ("s", "Matched edge or corner")):
        ab.scatter([], [], marker=marker, color="#637489", label=label)
    ab.axvline(0, color="#637489", lw=1, ls="--")
    ab.set(xlabel="Median mass minus reference [MeV]", ylabel="Central 68% half-width [MeV]",
           title="Mass bias and width")
    ab.legend(frameon=False, fontsize=9)
    for axis in (ax, ab):
        axis.grid(alpha=.16)
    save_figure(fig, path)


def run(output, figures):
    figures.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "font.size": 10})
    with np.load(output / "single.npz") as single:
        tag = str(single["tag"][0]) if "tag" in single else TAG
        fields = ("file_name", "run_id", "event_id", "particle", "beam", "split", "total_GeV",
                  "raw_GeV", "xy_mm", "outer_fraction", "true_xy")
        data = {key: single[key] for key in fields}
    model = fit(data)
    (output / "calibration.json").write_text(json.dumps(model, indent=2) + "\n")
    photon = photon_results(model, data, output, figures)
    with np.load(output / "pi0.npz") as pi0:
        results = pi0_results(model, pi0, output, figures)
    summary = dict(tag=tag, threshold_raw_MeV=THRESHOLD, photon=photon, pi0=results)
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Wide photon test: {photon['wide_test']} generated, {photon['inside']} front-face impacts, "
          f"{photon['measured']} reconstructed")
    for row in results["comparison"]:
        if row["region"] == "all":
            print(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--figures", type=Path, default=FIGURES)
    args = parser.parse_args()
    run(args.output, args.figures)
