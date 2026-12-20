"""Controlled comparisons on the frozen v02 split and fixed raw candidates."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from energy_fit import core
from pi0_clusters import HALF, PITCH, THRESHOLD, find_pairs
from pi0_mass import estimate, mass
from v02_analysis import direction
from v02_calibration import (fit, position_at_energy, position_terms, predict,
                             response_design, response_energy)


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def training(data, model, excluded=None):
    use = ((data["particle"] == "gamma") & (data["beam"] == "wideCone60mrad")
           & (data["split"] == "train") & (data["raw_GeV"] > 0)
           & (np.abs(data["true_xy"]) <= HALF).all(axis=1))
    if excluded is not None:
        use &= data["total_GeV"] != excluded
    raw, xy, outer, energy, truth = (data[key][use] for key in
        ("raw_GeV", "xy_mm", "outer_fraction", "total_GeV", "true_xy"))
    baseline = np.polyval(model["energy_scale"], raw)
    interval = (int(energy.min()), int(energy.max()))
    return baseline, xy, outer, energy, truth, interval


def controls(data, original, excluded=None):
    baseline, xy, outer, energy, truth, interval = training(data, original, excluded)
    pos = position_terms(xy)
    design = response_design(xy, outer, baseline, interval)
    n = pos.shape[-1]
    def energy_residual(response):
        return np.r_[np.log(response_energy(baseline, design, response) / energy) / .075,
                     response / .4]
    def position_residual(response, position):
        corrected = response_energy(baseline, design, response)
        error = position_at_energy(pos, corrected, interval, position.reshape(2, n)) - truth
        return np.r_[error.ravel() / 3., position[n:] / 8.]
    def joint_residual(params):
        return np.r_[energy_residual(params[:8]), position_residual(params[:8], params[8:])]
    efit = least_squares(energy_residual, np.zeros(8), loss="soft_l1")
    start = np.r_[original["position_separate"], np.zeros(n)]
    pfit = least_squares(lambda p: position_residual(efit.x, p), start, loss="soft_l1")
    init = np.r_[efit.x, pfit.x]
    joint = least_squares(joint_residual, init, loss="soft_l1")
    if not all(result.success for result in (efit, pfit, joint)):
        raise ValueError("Controlled calibration optimization failed")
    def params(a, b):
        return dict(original, energy_range_GeV=interval, energy_joint=a.tolist(),
                    position_joint=b.reshape(2, n).tolist())
    def losses(e, p):
        robust = lambda r: float((np.sqrt(1 + r*r) - 1).sum())
        return {"energy": robust(energy_residual(e)), "position": robust(position_residual(e, p))}
    diagnostics = {"C_loss": losses(efit.x, pfit.x), "D_from_C_loss": losses(joint.x[:8], joint.x[8:]),
                   "rank_and_condition_unscaled": [
                       dict(rank=int(np.linalg.matrix_rank(m)), singular_values=np.linalg.svd(m, compute_uv=False).tolist(),
                            condition=float(np.linalg.cond(m)))
                       for m in (design, pos.reshape(-1, n), joint.jac)]}
    return params(efit.x, pfit.x), params(joint.x[:8], joint.x[8:]), diagnostics


def predict_all(models, raw, xy, outer):
    baseline = predict(models[0], raw, xy, outer)
    return dict(A=baseline["energy_only"], B=baseline["separate"],
                C=predict(models[1], raw, xy, outer)["joint"], D=baseline["joint"],
                D_from_C=predict(models[2], raw, xy, outer)["joint"])


def bootstrap_delta(values_c, values_d, statistic, rng, repeats=300):
    delta = []
    for _ in range(repeats):
        sample = rng.integers(len(values_c), size=len(values_c))
        delta.append(statistic(values_d[sample]) - statistic(values_c[sample]))
    return np.quantile(delta, [.025, .975], axis=0).tolist()


def position_scan(models):
    x = np.linspace(-181.8, 181.8, 3637)
    xy = np.column_stack((x, x))
    features = position_terms(xy)
    result = {}
    base = features @ models[0]["position_separate"]
    result["B"] = dict(min_slope=float(np.min(np.diff(base[:, 0])/np.diff(x))),
                       output_mm=[float(base.min()), float(base.max())])
    for key, model in zip(("D", "C", "D_from_C"), models):
        coefficient = np.array(model["position_joint"])
        values = [position_at_energy(features, energy, model["energy_range_GeV"], coefficient)[:, 0]
                  for energy in np.linspace(*model["energy_range_GeV"], 81)]
        slopes = np.diff(values, axis=1) / np.diff(x)
        i, j = np.unravel_index(slopes.argmin(), slopes.shape)
        energies = np.linspace(*model["energy_range_GeV"], 81)
        result[key] = dict(min_slope=float(slopes[i, j]), negative_steps=int((slopes < 0).sum()),
                           worst_raw_mm=float(x[j]), worst_energy_GeV=float(energies[i]),
                           output_mm=[float(np.min(values)), float(np.max(values))])
    return result


def region(truth):
    return (np.abs(truth) > HALF-PITCH).sum(axis=-1)


def photon_table(data, models, rng):
    selected = ((data["particle"] == "gamma") & (data["beam"] == "wideCone60mrad")
                & (data["split"] == "test") & (np.abs(data["true_xy"]) <= HALF).all(axis=1))
    good = selected & (data["raw_GeV"] > 0)
    energy = data["total_GeV"][good]
    truth = data["true_xy"][good]
    output = predict_all(models, *(data[key][good] for key in ("raw_GeV", "xy_mm", "outer_fraction")))
    rows = []
    common_valid = np.logical_and.reduce([np.isfinite(reco) & (reco > 0)
                                         & np.isfinite(xy).all(axis=1)
                                         for reco, xy in output.values()])
    for nominal in ("all", *np.unique(energy)):
        select_incident = selected if nominal == "all" else selected & (data["total_GeV"] == nominal)
        for area in ("all", 0, 1, 2):
            incident = select_incident if area == "all" else select_incident & (region(data["true_xy"]) == area)
            mask = incident[good]
            if not mask.any():
                continue
            for method, (reco, xy) in output.items():
                valid = mask & np.isfinite(reco) & (reco > 0) & np.isfinite(xy).all(axis=1)
                valid_count = int(valid.sum())
                valid = mask & common_valid
                if not valid.any():
                    continue
                err = reco[valid]/energy[valid]-1
                delta = xy[valid]-truth[valid]
                peak = core(reco[valid]) if nominal != "all" and len(err) >= 20 else None
                rows.append(dict(energy=nominal, region=area, method=method, incident=int(incident.sum()),
                                 clustered=int(mask.sum()), valid=valid_count, common_valid=int(valid.sum()),
                                 efficiency=valid_count/incident.sum(), energy_bias=float(np.mean(err)),
                                 energy_rmse=float(np.sqrt(np.mean(err**2))),
                                 core_sigma_over_mu=peak[1]/peak[0] if peak else "",
                                 core_sigma_over_truth=peak[1]/nominal if peak and nominal != "all" else "",
                                 full_std_over_truth=float(np.std(err, ddof=1)) if len(err)>1 else "",
                                 low_tail=float(np.mean(err < -.20)),
                                 bias_x=float(delta[:, 0].mean()), bias_y=float(delta[:, 1].mean()),
                                 std_x=float(delta[:, 0].std(ddof=1)) if len(delta)>1 else "",
                                 std_y=float(delta[:, 1].std(ddof=1)) if len(delta)>1 else "",
                                 rmse_x=float(np.sqrt(np.mean(delta[:, 0]**2))),
                                 rmse_y=float(np.sqrt(np.mean(delta[:, 1]**2))),
                                 rmse_xy=float(np.sqrt(np.mean(delta**2))),
                                 radial_rmse=float(np.sqrt(np.mean(np.sum(delta**2, axis=1)))),
                                 containment_68=float(np.quantile(np.linalg.norm(delta, axis=1), .68))))
    c, d = (output[key][1]-truth for key in ("C", "D"))
    common = np.isfinite(c).all(axis=1) & np.isfinite(d).all(axis=1)
    interval = bootstrap_delta(c[common], d[common], lambda a: np.sqrt(np.mean(a*a)), rng)
    return rows, interval


def pairing(raw, truth):
    d = np.linalg.norm(raw[:, :, None]-truth[:, None, :], axis=-1)
    return np.minimum(np.maximum(d[:, 0, 0], d[:, 1, 1]),
                      np.maximum(d[:, 0, 1], d[:, 1, 0]))


def pi0_table(data, models, rng):
    selection = data["selected"]
    inputs = [data[key][selection] for key in ("raw_GeV", "xy_mm", "outer_fraction")]
    outputs = predict_all(models, *inputs)
    for label, shifted in (("C", outputs["C"]), ("D", outputs["D"])):
        outputs[label+"_energy_only"] = shifted[0], outputs["B"][1]
        outputs[label+"_position_only"] = outputs["B"][0], shifted[1]
    valid = {key: ((np.isfinite(e) & (e > 0)).all(axis=1) & np.isfinite(xy).all(axis=(1,2)))
             for key, (e, xy) in outputs.items()}
    common = np.logical_and.reduce(list(valid.values()))
    masses = {key: mass(1000*e[common], direction(xy[common])) for key, (e, xy) in outputs.items()}
    truth = data["true_xy"][selection]
    inside = data["inside"][selection].all(axis=1)
    matched = inside & (pairing(inputs[1], truth) < PITCH)
    outer = (region(truth) > 0).any(axis=1)
    rows = []
    for area, group in (("all", np.ones(len(common), bool)), ("matched", matched),
                        ("edge_or_corner", matched & outer), ("interior", matched & ~outer)):
        for key, values in masses.items():
            shared = values[group[common]]
            if not len(shared):
                continue
            median, width = estimate(shared)
            rows.append(dict(region=area, method=key, generated=len(selection),
                             inside_total=int(data["inside"].all(axis=1).sum()), raw_selected=int(group.sum()),
                             valid_method=int((group & valid[key]).sum()), common_valid=len(shared),
                             median_MeV=median, bias_MeV=median-134.9768, w68_MeV=width,
                             tail_fraction=np.mean((shared < 65) | (shared > 190))))
    interval = bootstrap_delta(masses["C"], masses["D"], estimate, rng)
    baseline_energy = outputs["A"][0]
    low, high = models[0]["energy_range_GeV"]
    counts = {key: dict(nonfinite=int((~np.isfinite(e)).sum()), nonpositive=int((e <= 0).sum()),
                        below=int(((e > 0) & (e < low)).sum()), above=int((e > high).sum()))
              for key, e in [("raw", inputs[0]), ("baseline", baseline_energy),
                             *((key, outputs[key][0]) for key in ("C", "D", "D_from_C"))]}
    return rows, interval, counts


def clustering(single, pi0, centers, scale):
    rows = []
    p_truth = pi0["true_xy"]
    inside = pi0["inside"].all(axis=1)
    softer = pi0["true_energy"].min(axis=1)/1000
    separation = np.linalg.norm(p_truth[:, 0] - p_truth[:, 1], axis=1)/PITCH
    asymmetry = np.abs(np.diff(pi0["true_energy"], axis=1)[:, 0])/pi0["true_energy"].sum(axis=1)
    groups = {"all": np.ones(len(inside), bool), "separation_lt_2pitch": separation < 2,
              "separation_ge_2pitch": separation >= 2, "asymmetry_lt_0.5": asymmetry < .5,
              "asymmetry_ge_0.5": asymmetry >= .5, "soft_lt_1GeV": softer < 1,
              "soft_1_to_2GeV": (softer >= 1) & (softer < 2), "soft_ge_2GeV": softer >= 2,
              "interior": (region(p_truth) == 0).all(axis=1),
              "edge": (region(p_truth).max(axis=1) == 1),
              "corner": (region(p_truth).max(axis=1) == 2)}
    photon = (single["particle"] == "gamma") & (single["split"] == "test")
    photon_plane = single["plane_mev"][photon]
    true = single["true_xy"][photon]
    photon_energy = single["total_GeV"][photon]
    for merge in (False, True):
        _, weights, _ = find_pairs(pi0["plane_mev"], merge_plateaus=merge)
        window = weights * pi0["plane_mev"][:, None]
        total = window.sum(axis=2)
        xy = (window @ centers) / np.where(total > 0, total, np.nan)[..., None]
        worst = pairing(xy, p_truth)
        projected = pairing(xy * 5000/5175, p_truth)
        _, sw, _ = find_pairs(photon_plane, merge_plateaus=merge)
        fake = (sw * photon_plane[:, None]).sum(axis=2).min(axis=1)
        for threshold in (25, 50, THRESHOLD, 150, 200):
            selected = total.min(axis=1) >= threshold
            for area, mask in groups.items():
                denom = int((inside & mask).sum())
                candidates = int((selected & mask).sum())
                matched = int((inside & mask & selected & (worst < PITCH)).sum())
                valid = selected & mask
                reco = np.polyval(scale, total[valid] / 1000)
                good = (np.isfinite(reco) & (reco > 0)).all(axis=1)
                masses = mass(1000 * reco[good], direction(xy[valid][good]))
                width = estimate(masses)[1] if len(masses) else ""
                rows.append(dict(sample="pi0", algorithm="merged" if merge else "legacy",
                    threshold_MeV=threshold, bin=area, events=int(mask.sum()), inside=denom,
                    selected=candidates, selected_inside=int((inside & mask & selected).sum()),
                    matched=matched, matched_half_pitch=int((inside & mask & selected & (worst<PITCH/2)).sum()),
                    matched_1p5_pitch=int((inside & mask & selected & (worst<1.5*PITCH)).sum()),
                    matched_projected=int((inside & mask & selected & (projected<PITCH)).sum()),
                    efficiency=matched/denom if denom else "", purity=matched/candidates if candidates else "",
                    unclassified_or_unmatched=candidates-matched, mass_w68_MeV=width))
            for e in np.unique(photon_energy):
                for area in (0, 1, 2):
                    mask = (photon_energy == e) & (region(true) == area) & (np.abs(true) <= HALF).all(axis=1)
                    n = int(mask.sum())
                    if n:
                        rows.append(dict(sample="single_fake_double", algorithm="merged" if merge else "legacy",
                             threshold_MeV=threshold, bin=f"{e}GeV_region{area}", events=n, inside=n,
                             selected=int((mask & (fake >= threshold)).sum()), selected_inside="",
                             matched="", matched_half_pitch="", matched_1p5_pitch="", matched_projected="",
                             efficiency=float((fake[mask] >= threshold).mean()), purity="",
                             unclassified_or_unmatched="", mass_w68_MeV=""))
    return rows


def leave_one_energy_out(single, models):
    rows = []
    for beam, energies in (("wideCone60mrad", (1, 2, 5)),
                           ("uniform_cone", (1, 2, 5, 10, 50, 100, 200, 300))):
        for energy in energies:
            model = fit(single, excluded_energy=energy)
            use = ((single["particle"] == "gamma") & (single["beam"] == beam)
                   & (single["split"] == "test") & (single["total_GeV"] == energy)
                   & (single["raw_GeV"] > 0) & (np.abs(single["true_xy"]) <= HALF).all(axis=1))
            inputs = [single[key][use] for key in ("raw_GeV", "xy_mm", "outer_fraction")]
            truth = single["true_xy"][use]
            for label, fit_model in (("all_train", models[0]), ("energy_excluded", model)):
                reco, xy = predict(fit_model, *inputs)["joint"]
                rows.append(dict(beam=beam, energy_GeV=energy, model=label, events=int(use.sum()),
                                 position_RMSE_mm=float(np.sqrt(np.mean((xy-truth)**2))),
                                 energy_relative_rmse=float(np.sqrt(np.mean((reco/energy-1)**2))),
                                 position_energy_low=fit_model["energy_range_GeV"][0],
                                 position_energy_high=fit_model["energy_range_GeV"][1]))
    return rows


def training_bootstrap(single, pi0, rng, repeats=16):
    fields = ("raw_GeV", "xy_mm", "outer_fraction", "particle", "beam", "split", "total_GeV", "true_xy")
    train = (single["split"] == "train") & (single["particle"] == "gamma")
    shards = single["file_name"]
    indices = []
    for beam, energy in sorted(set(zip(single["beam"][train], single["total_GeV"][train]))):
        use = train & (single["beam"] == beam) & (single["total_GeV"] == energy)
        names = np.unique(shards[use])
        indices.append([np.flatnonzero(use & (shards == name)) for name in names])
    test = ((single["particle"] == "gamma") & (single["beam"] == "wideCone60mrad")
            & (single["split"] == "test") & (single["raw_GeV"] > 0)
            & (np.abs(single["true_xy"]) <= HALF).all(axis=1))
    use_pi0 = pi0["selected"]
    photon_inputs = [single[key][test] for key in ("raw_GeV", "xy_mm", "outer_fraction")]
    pi0_inputs = [pi0[key][use_pi0] for key in ("raw_GeV", "xy_mm", "outer_fraction")]
    truth = single["true_xy"][test]
    draws, failures = [], []
    for replica in range(repeats):
        index = np.concatenate([shard_group[i] for shard_group in indices
                                for i in rng.integers(len(shard_group), size=len(shard_group))])
        sample = {key: single[key][index] for key in fields}
        try:
            d = fit(sample)
            c, _, _ = controls(sample, d)
            pc, pd = [predict(m, *photon_inputs)["joint"][1] for m in (c,d)]
            a = rng.integers(len(truth), size=len(truth))
            mm = [predict(m, *pi0_inputs)["joint"] for m in (c,d)]
            common = np.logical_and.reduce([((np.isfinite(e) & (e>0)).all(axis=1)
                                             & np.isfinite(xy).all(axis=(1,2))) for e,xy in mm])
            masses = [mass(1000*e[common], direction(xy[common])) for e,xy in mm]
            b = rng.integers(len(masses[0]), size=len(masses[0]))
            rmse_diff = np.sqrt(np.mean((pd[a]-truth[a])**2)) - np.sqrt(np.mean((pc[a]-truth[a])**2))
            draws.append([rmse_diff, *(estimate(masses[1][b])-estimate(masses[0][b]))])
        except (ValueError, np.linalg.LinAlgError) as exc:
            failures.append(dict(replica=replica, reason=str(exc)))
    return dict(repetitions=repeats, successful=len(draws), failures=failures,
                columns=["position_RMSE_mm", "pi0_median_MeV", "pi0_w68_MeV"],
                D_minus_C_ci95=np.quantile(draws,[.025,.975],axis=0).tolist() if draws else None)

def audit_figure(output, photons, pi0, models):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7), layout="constrained")
    methods = ("A", "B", "C", "D", "D_from_C")
    colors = ("#536886", "#087f8c", "#486b37", "#c34c32", "#82528d")
    for i, (method, color) in enumerate(zip(methods, colors)):
        by_energy = [row for row in photons if row["method"] == method
                     and row["region"] == "all" and row["energy"] != "all"]
        axes[0, 0].plot([row["energy"] for row in by_energy], [row["rmse_xy"] for row in by_energy],
                        marker="o", label=method, color=color)
    axes[0, 0].set(xlabel="Photon energy [GeV]", ylabel="Pooled position RMSE [mm]")
    axes[0, 0].legend()
    use = pi0["selected"]
    predictions = predict_all(models, *(pi0[key][use] for key in ("raw_GeV", "xy_mm", "outer_fraction")))
    valid = np.logical_and.reduce([(np.isfinite(e) & (e > 0)).all(axis=1)
                                  & np.isfinite(xy).all(axis=(1,2)) for e,xy in predictions.values()])
    true_energy = pi0["true_energy"][use][valid]
    truth = pi0["true_xy"][use][valid]
    separation = np.linalg.norm(truth[:, 0]-truth[:, 1], axis=1)/PITCH
    asymmetry = np.abs(true_energy[:, 0]-true_energy[:, 1])/true_energy.sum(axis=1)
    inside = pi0["inside"][use][valid].all(axis=1)
    for method, color in zip(methods, colors):
        reco, xy = predictions[method]
        m = mass(1000*reco[valid], direction(xy[valid]))
        axes[0, 1].hist(m, bins=np.arange(0, max(200, m.max())+2, 2),
                        histtype="step", label=method, color=color)
        for ax, property_values, edges in [(axes[1,0], separation, [0,2,3,4,5,6,8,12]),
                                          (axes[1,1], asymmetry, np.linspace(0,1,9))]:
            medians = []
            for low, high in zip(edges[:-1], edges[1:]):
                group = (property_values >= low) & (property_values < high) & inside
                medians.append(np.median(m[group]) if group.any() else np.nan)
            ax.plot((np.asarray(edges[1:])+edges[:-1])/2, medians, marker="o", color=color)
    axes[0, 1].set(xlabel="Diphoton mass [MeV]", ylabel="Events / 2 MeV")
    axes[0, 1].legend()
    axes[1, 0].set(xlabel="True separation / cell pitch", ylabel="Median mass [MeV]")
    axes[1, 1].set(xlabel="True energy asymmetry", ylabel="Median mass [MeV]")
    for ax in axes[1]:
        ax.axhline(134.9768, color=".5", linestyle="--")
    fig.savefig(output, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixed", type=Path)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("geometry", type=Path)
    args = parser.parse_args()
    output = args.fixed.parent
    with np.load(args.fixed/"single.npz") as cache:
        single = {key: cache[key] for key in cache.files}
    with np.load(args.fixed/"pi0.npz") as cache:
        pi0 = {key: cache[key] for key in cache.files}
    original = fit(single)
    c, fine, diag = controls(single, original)
    models = original, c, fine
    rng = np.random.default_rng(20261219)
    photons, photo_ci = photon_table(single, models, rng)
    masses, mass_ci, counts = pi0_table(pi0, models, rng)
    centers = np.column_stack([np.genfromtxt(args.geometry, names=True, delimiter=",")[f"{axis}_center_mm"]
                               for axis in "xy"])
    write(output/"photon_calibration_comparison.csv", photons)
    write(output/"pi0_calibration_comparison.csv", masses)
    write(output/"clustering_diagnostics.csv", clustering(single, pi0, centers, original["energy_scale"]))
    with (args.baseline/"pi0_comparison.csv").open() as stream:
        old = {r["method"]: r for r in csv.DictReader(stream) if r["region"] == "all"}
    with (args.fixed/"pi0_comparison.csv").open() as stream:
        new = {r["method"]: r for r in csv.DictReader(stream) if r["region"] == "all"}
    if old.keys() != new.keys():
        raise ValueError("Baseline and fixed mass methods differ")
    comparison = [dict(method=a["method"], old_candidates=a["candidates"], fixed_candidates=b["candidates"],
                       old_median_MeV=a["median_MeV"], fixed_median_MeV=b["median_MeV"],
                       old_w68_MeV=a["w68_MeV"], fixed_w68_MeV=b["w68_MeV"])
                  for a,b in ((old[key], new[key]) for key in old)]
    write(output/"baseline_vs_fixed.csv", comparison)
    diag.update(models=dict(D=original,C=c,D_from_C=fine), coordinate_scan=position_scan(models),
                pi0_energy_counts=counts, photon_D_minus_C_RMSE_ci95=photo_ci,
                pi0_D_minus_C_median_w68_ci95=mass_ci, bootstrap_seed=20261219, bootstrap_repetitions=300,
                bootstrap_scope="paired held-out events; calibration held fixed")
    write(output/"leave_one_energy_out.csv", leave_one_energy_out(single, models))
    audit_figure(output/"method_comparison.png", photons, pi0, models)
    _, xy, _, energy, _, _ = training(single, original)
    diag["training_support"] = dict(
        energy={str(n): int((energy == n).sum()) for n in np.unique(energy)},
        coordinate_counts=np.histogram(np.abs(xy).ravel(), bins=[0,155,170,177,181.80001])[0].tolist())
    photon_test = (single["particle"] == "gamma") & (single["split"] == "test")
    clustered = photon_test & (single["raw_GeV"] > 0)
    photon_predictions = predict_all(models, *(single[key][clustered]
                                     for key in ("raw_GeV", "xy_mm", "outer_fraction")))
    low, high = original["energy_range_GeV"]
    wide_test = clustered & (single["beam"] == "wideCone60mrad") & (np.abs(single["true_xy"]) <= HALF).all(axis=1)
    actual_x = single["xy_mm"][wide_test]
    actual_predict = predict(original, single["raw_GeV"][wide_test], actual_x, single["outer_fraction"][wide_test])
    corrected_energy = actual_predict["joint"][0]
    pos_plus = position_at_energy(position_terms(actual_x + .01), corrected_energy, original["energy_range_GeV"],
                                  np.asarray(original["position_joint"]))
    pos_minus = position_at_energy(position_terms(actual_x - .01), corrected_energy, original["energy_range_GeV"],
                                   np.asarray(original["position_joint"]))
    diag["D_observed_fixed_energy_negative_slope"] = int((pos_plus < pos_minus).sum())
    diag["photon_test_zero_clusters"] = int((photon_test & ~clustered).sum())
    diag["photon_test_energy_counts"] = {
        key: dict(nonfinite=int((~np.isfinite(e)).sum()), nonpositive=int((e <= 0).sum()),
                  below=int(((e > 0) & (e < low)).sum()), above=int((e > high).sum()))
        for key, e in [("raw", single["raw_GeV"][photon_test]),
                       *((key, value[0]) for key, value in photon_predictions.items())]}
    diag["split_overlap"] = len(set(single["file_name"][single["split"]=="train"])
                                & set(single["file_name"][single["split"]=="test"]))
    total_p = pi0["true_p"].sum(axis=1)
    e = pi0["true_energy"]
    invariant = mass(e, pi0["true_p"]/e[...,None])
    closure = np.sqrt(e.sum(axis=1)**2 - np.sum(total_p**2, axis=1))
    np.testing.assert_allclose(invariant, closure, rtol=0, atol=1e-8)
    np.testing.assert_allclose(invariant, 134.9768, rtol=0, atol=.001)
    diag["all_pi0_truth_mass_MeV"] = [float(invariant.min()), float(invariant.max())]
    diag["training_shard_bootstrap"] = training_bootstrap(single, pi0, np.random.default_rng(20261220))
    diag["training_shard_bootstrap"]["seed"] = 20261220
    (output/"calibration_diagnostics.json").write_text(json.dumps(diag, indent=2, allow_nan=False)+"\n")
    print(output)


if __name__ == "__main__":
    main()
