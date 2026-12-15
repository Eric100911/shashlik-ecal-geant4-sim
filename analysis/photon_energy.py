#!/usr/bin/env python3
"""Reconstruct and calibrate the energy of the single-photon production scan."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
import numpy as np
from scipy.optimize import curve_fit

matplotlib.use("Agg")
from matplotlib import pyplot as plt

if __package__:
    from .inspect_hits import read_events, read_geometry
else:
    from inspect_hits import read_events, read_geometry


ENERGIES_GEV = (1, 2, 5, 10, 50, 100, 200, 300)


def cluster_cells(ps_mev, ecal_mev, nx, ny):
    """Return the seed, summed PS+ECAL grid and mask for its clipped 3×3 window."""
    if ps_mev.shape != ecal_mev.shape or ps_mev.ndim != 2 or ps_mev.shape[1] != nx * ny:
        raise ValueError("PS and projected ECAL must have shape (events, nx * ny)")
    deposits = ps_mev + ecal_mev
    cell = np.arange(nx * ny)
    seeds = deposits.argmax(axis=1)
    neighbors = (
        (abs(cell % nx - (seeds % nx)[:, None]) <= 1)
        & (abs(cell // nx - (seeds // nx)[:, None]) <= 1)
    )
    return seeds, deposits, neighbors


def cluster_energy(ps_mev, ecal_mev, nx, ny):
    """Return the seed and clustered energy in MeV, with seed -1 for an empty event."""
    seeds, deposits, neighbors = cluster_cells(ps_mev, ecal_mev, nx, ny)
    energy = np.sum(deposits, axis=1, where=neighbors)
    return np.where(energy > 0, seeds, -1), energy


def read_photons(path, energy_gev, count):
    x, y, _, _ = read_geometry(path.with_name("cell_geometry.csv"))
    events = read_events(path, len(x) * len(y))
    if len(events["event_id"]) != count or count != 2000:
        raise ValueError(f"{path}: expected 2000 photon events")
    if (
        "ecal_layers_MeV" not in events
        or not np.all(events["gen_pdgid"] == 22)
        or not np.allclose(events["gen_kinetic_energy_MeV"], 1000 * energy_gev, rtol=0, atol=1e-6)
    ):
        raise ValueError(f"{path}: expected Phase 2 photons at {energy_gev} GeV")
    seed, deposit = cluster_energy(events["ps_edep_MeV"], events["ecal_edep_MeV"], len(x), len(y))
    return {
        "file": path.name,
        "run_id": events["run_id"],
        "event_id": events["event_id"],
        "seed_cell_id": seed,
        "cluster_GeV": deposit / 1000,
    }


def gaussian(x, height, mean, width):
    return height * np.exp(-0.5 * ((x - mean) / width) ** 2)


def fit_peak(deposits_gev):
    """Fit a Gaussian core inside median ± 2.5 scaled MAD."""
    deposits = deposits_gev[deposits_gev > 0]
    if len(deposits) < 30:
        raise ValueError("Too few nonzero clusters for a Gaussian peak fit")
    median = np.median(deposits)
    scale = 1.4826 * np.median(abs(deposits - median))
    if scale <= 0:
        raise ValueError("Cluster energies have no measurable core width")
    low, high = median - 2.5 * scale, median + 2.5 * scale
    counts, edges = np.histogram(deposits, bins=30, range=(low, high))
    centers = (edges[1:] + edges[:-1]) / 2
    params, covariance = curve_fit(
        gaussian, centers, counts, p0=(counts.max(), median, scale),
        bounds=([0, low, scale / 10], [np.inf, high, 4 * scale]),
        sigma=np.sqrt(np.maximum(counts, 1)), absolute_sigma=True,
    )
    height, mean, width = params
    core = dict(low_GeV=low, high_GeV=high, height=height, bin_width_GeV=edges[1] - edges[0])
    return mean, width, covariance[1:, 1:], core


def calibrate_energy(cluster_gev, slope, intercept_gev):
    """Apply the photon energy scale. Input and output are in GeV."""
    return slope * cluster_gev + intercept_gev


def resolution_model(energy, alpha_squared, beta_squared, gamma_squared):
    return np.sqrt(alpha_squared / energy + beta_squared + gamma_squared / energy**2)


def fit_energy_scale(peaks):
    """Fit the linear photon scale from Gaussian fits in scan energy order."""
    energy = np.array(ENERGIES_GEV)
    means = np.array([mean for mean, _, _, _ in peaks])
    errors = np.sqrt([cov[0, 0] for _, _, cov, _ in peaks])
    # The reference energy is fixed, so fit the measured peak as a function
    # of reference energy with errors on the peak, then invert the line.
    (response, offset), line_cov = np.polyfit(energy, means, 1, w=1 / errors, cov="unscaled")
    if response <= 0:
        raise ValueError("The photon calibration slope must be positive")
    slope, intercept = 1 / response, -offset / response
    jacobian = np.array([[-slope**2, 0], [offset * slope**2, -slope]])
    calib_cov = jacobian @ line_cov @ jacobian.T
    return dict(slope=slope, intercept_GeV=intercept, covariance=calib_cov.tolist(),
                chi2=float(np.sum(((means - response * energy - offset) / errors)**2)),
                ndf=len(energy) - 2)


def fit_scan(samples):
    peaks = [fit_peak(samples[energy]["cluster_GeV"]) for energy in ENERGIES_GEV]
    calibration = fit_energy_scale(peaks)
    slope, intercept = calibration["slope"], calibration["intercept_GeV"]
    energy = np.array(ENERGIES_GEV)

    rows = []
    for nominal, (mean, width, covariance, core) in zip(ENERGIES_GEV, peaks):
        calibrated_mean = calibrate_energy(mean, slope, intercept)
        calibrated_width = slope * width
        ratio = calibrated_width / calibrated_mean
        # Propagate the peak fit covariance with a fixed global calibration.
        gradient = slope * np.array([-ratio, 1]) / calibrated_mean
        deposits = samples[nominal]["cluster_GeV"]
        rows.append(dict(
            true_GeV=nominal, events=len(deposits), nonzero_clusters=int(np.count_nonzero(deposits)),
            peak_GeV=mean, peak_error_GeV=np.sqrt(covariance[0, 0]), width_GeV=width,
            calibrated_peak_GeV=calibrated_mean, calibrated_width_GeV=calibrated_width,
            closure=calibrated_mean / nominal - 1,
            resolution=ratio, resolution_error=np.sqrt(gradient @ covariance @ gradient),
        ))
    ratios = np.array([row["resolution"] for row in rows])
    ratio_errors = np.array([row["resolution_error"] for row in rows])
    squared, covariance = curve_fit(
        resolution_model, energy, ratios, p0=(0.01, 0.0001, 0.001),
        bounds=(0, np.inf), sigma=ratio_errors, absolute_sigma=True,
    )
    squared[squared < 1e-12] = 0
    alpha, beta, gamma = np.sqrt(squared)
    return {
        "calibration": calibration,
        "resolution_fit": dict(alpha_sqrt_GeV=alpha, beta=beta, gamma_GeV=gamma,
                               squared_parameter_covariance=covariance.tolist(),
                               chi2=float(np.sum(((ratios - resolution_model(energy, *squared))
                                                  / ratio_errors)**2)),
                               ndf=len(energy) - 3),
        "points": rows,
        "gaussian_cores": {energy: peak[3] for energy, peak in zip(ENERGIES_GEV, peaks)},
    }


def write_tables(output, samples, summary):
    calibration = summary["calibration"]
    slope, intercept = calibration["slope"], calibration["intercept_GeV"]
    with (output / "photon_events.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["file", "run_id", "event_id", "true_GeV", "seed_cell_id",
                         "cluster_GeV", "reco_GeV"])
        for energy, sample in samples.items():
            for run, event, seed, deposit in zip(
                sample["run_id"], sample["event_id"], sample["seed_cell_id"], sample["cluster_GeV"]
            ):
                reco = calibrate_energy(deposit, slope, intercept) if seed >= 0 else ""
                writer.writerow([sample["file"], run, event, energy, seed, deposit, reco])
    with (output / "photon_energy_scan.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary["points"][0]))
        writer.writeheader()
        writer.writerows(summary["points"])
    (output / "photon_energy_fit.json").write_text(json.dumps(summary, indent=2) + "\n")


def plot_scan(output, samples, summary):
    rows = summary["points"]
    energy = np.array(ENERGIES_GEV)
    calibration = summary["calibration"]
    slope, intercept = calibration["slope"], calibration["intercept_GeV"]
    peaks = np.array([row["peak_GeV"] for row in rows])
    errors = np.array([row["peak_error_GeV"] for row in rows])

    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    axes[0].errorbar(peaks, energy, xerr=errors, fmt="o", label="Gaussian peak")
    x = np.linspace(0, peaks.max() * 1.04, 160)
    axes[0].plot(x, calibrate_energy(x, slope, intercept),
                 label=f"E = {slope:.4f} μ {intercept:+.4f} GeV")
    axes[0].set(xlabel="Cluster peak [GeV]", ylabel="True energy [GeV]")
    axes[0].legend()
    axes[1].errorbar(energy, 100 * np.array([row["closure"] for row in rows]),
                     yerr=100 * slope * errors / energy, fmt="o")
    axes[1].axhline(0, color="0.5", lw=1)
    axes[1].set(xscale="log", xlabel="True energy [GeV]", ylabel="Calibration residual [%]")
    fig.savefig(output / "calibration.png", dpi=180)
    plt.close(fig)

    for calibrated in (False, True):
        fig, axes = plt.subplots(2, 4, figsize=(12, 6), layout="constrained")
        for ax, row in zip(axes.flat, rows):
            nominal = row["true_GeV"]
            cluster = samples[nominal]["cluster_GeV"]
            values = cluster[cluster > 0]
            if calibrated:
                values = calibrate_energy(values, slope, intercept)
                mean, width = row["calibrated_peak_GeV"], row["calibrated_width_GeV"]
            else:
                mean, width = row["peak_GeV"], row["width_GeV"]
            low, high = mean - 5 * width, mean + 5 * width
            _, edges, _ = ax.hist(values, bins=45, range=(low, high), color="#09689c", alpha=0.65,
                                  label="Events")
            core = summary["gaussian_cores"][nominal]
            fit_x = np.linspace(core["low_GeV"], core["high_GeV"], 160)
            fit_bin_width = core["bin_width_GeV"]
            if calibrated:
                fit_x = calibrate_energy(fit_x, slope, intercept)
                fit_bin_width *= slope
            height = core["height"] * (edges[1] - edges[0]) / fit_bin_width
            ax.plot(fit_x, gaussian(fit_x, height, mean, width), color="#c14d18",
                    lw=1.5, label="Gaussian core fit")
            excluded = len(cluster) - np.count_nonzero((values >= low) & (values <= high))
            if excluded:
                ax.text(0.96, 0.96, f"Outside / empty: {excluded}", transform=ax.transAxes,
                        ha="right", va="top", fontsize=8)
            ax.set(title=f"{nominal} GeV", xlabel="Reconstructed energy [GeV]" if calibrated
                   else "Cluster energy [GeV]", ylabel="Events")
        axes.flat[0].legend(fontsize=8)
        fig.savefig(output / ("calibrated_spectra.png" if calibrated else "cluster_spectra.png"), dpi=180)
        plt.close(fig)

    fit = summary["resolution_fit"]
    fig, ax = plt.subplots(figsize=(6.6, 4.5), layout="constrained")
    ax.errorbar(energy, [100 * row["resolution"] for row in rows],
                yerr=[100 * row["resolution_error"] for row in rows], fmt="o", label="Gaussian core")
    x = np.geomspace(energy.min(), energy.max(), 200)
    ax.plot(x, 100 * resolution_model(x, fit["alpha_sqrt_GeV"]**2, fit["beta"]**2,
                                      fit["gamma_GeV"]**2), label="Resolution fit")
    ax.set(xscale="log", xlabel="True energy [GeV]", ylabel="σ / μ [%]")
    ax.legend()
    fig.savefig(output / "resolution.png", dpi=180)
    plt.close(fig)


def photon_runs(manifest):
    """Return the ROOT path and expected count for each required photon energy."""
    with manifest.open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream)
                if row["particle"] == "gamma" and row["channel"] == "directShower"]
    runs = {float(row["total_GeV"]): row for row in rows}
    if len(rows) != len(ENERGIES_GEV) or set(runs) != set(ENERGIES_GEV):
        raise ValueError("Expected one direct-photon file per required energy")
    if len({(row["density_g_cm3"], row["beam"]) for row in rows}) != 1:
        raise ValueError("Photon files must have the same density and beam configuration")
    root_dir = manifest.parent / "root"
    return {energy: (root_dir / runs[energy]["file"], int(runs[energy]["events"]))
            for energy in ENERGIES_GEV}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="production manifest.csv")
    parser.add_argument("--output-dir", type=Path, default=Path("output/photon_energy"))
    args = parser.parse_args()
    samples = {energy: read_photons(path, energy, count)
               for energy, (path, count) in photon_runs(args.manifest).items()}
    summary = fit_scan(samples)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_tables(args.output_dir, samples, summary)
    plot_scan(args.output_dir, samples, summary)
    calibration = summary["calibration"]
    print(f"E_reco = {calibration['slope']:.6f} E_cluster {calibration['intercept_GeV']:+.6f} GeV")
    for point in summary["points"]:
        print(f"{point['true_GeV']:3} GeV: {point['nonzero_clusters']:4}/{point['events']} "
              f"nonzero clusters, resolution {point['resolution']:.3%}")
    print(f"Outputs: {args.output_dir}")


if __name__ == "__main__":
    main()
