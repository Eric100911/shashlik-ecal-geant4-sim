"""Plot v02 narrow-beam photon spectra, calibration and energy resolution."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
from scipy.stats import norm

from energy_fit import core, estimate, model, resolution
from energy_inputs import ENERGIES
from v02_calibration import energy_scale
from v02_inputs import OUTPUT


def plot_spectra(output, nominal, spectra, peaks, calibrated):
    label = "Calibrated energy" if calibrated else "Raw cluster energy"
    fig, axes = plt.subplots(2, 4, figsize=(12, 6), layout="constrained")
    for ax, energy, values, (mean, width, count) in zip(axes.flat, nominal, spectra, peaks):
        display = (mean - 5 * width, mean + 5 * width)
        _, edges, _ = ax.hist(values, bins=40, range=display, histtype="stepfilled",
                              color="#276891", alpha=.35, label="Test events")
        q16, median, q84 = np.percentile(values, [16, 50, 84])
        half_window = 1.25 * (q84 - q16)
        low, high = median - half_window, median + half_window
        x = np.linspace(low, high, 160)
        fraction = norm.cdf(high, mean, width) - norm.cdf(low, mean, width)
        ax.plot(x, count * (edges[1] - edges[0]) * norm.pdf(x, mean, width) / fraction,
                color="#bb572d", label="Gaussian core")
        outside = np.count_nonzero((values < display[0]) | (values > display[1]))
        ax.text(.97, .95, f"Outside: {outside}", transform=ax.transAxes,
                ha="right", va="top", fontsize=8)
        ax.set(title=f"{energy:g} GeV", xlabel=f"{label} [GeV]", ylabel="Events / bin")
    axes.flat[0].legend(loc="upper left", fontsize=7)
    fig.savefig(output / ("calibrated_spectra.png" if calibrated else "cluster_spectra.png"), dpi=180)
    plt.close(fig)


def plot_calibration(output, nominal, train_peaks, scale, test_peaks, test_mean_errors):
    means, widths, counts = np.asarray(train_peaks).T
    slope, intercept = scale
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    axes[0].errorbar(means, nominal, xerr=widths / np.sqrt(counts), fmt="o", label="Training peaks")
    x = np.linspace(0, means.max() * 1.04, 200)
    axes[0].plot(x, np.polyval(scale, x), label=f"E = {slope:.5f} × raw {intercept:+.5f} GeV")
    axes[0].set(xlabel="Raw peak [GeV]", ylabel="True energy [GeV]")
    axes[0].legend()
    test_means = np.asarray(test_peaks)[:, 0]
    axes[1].errorbar(nominal, 100 * (test_means / nominal - 1),
                     yerr=100 * test_mean_errors / nominal, fmt="o", label="Held-out peaks")
    axes[1].axhline(0, color=".45", lw=1)
    axes[1].set(xscale="log", xlabel="True energy [GeV]", ylabel="Peak residual [%]")
    axes[1].legend()
    fig.savefig(output / "calibration.png", dpi=180)
    plt.close(fig)


def plot_comparison(output, nominal, raw_spectra, calibrated_spectra):
    fig, axes = plt.subplots(2, 4, figsize=(12, 6), layout="constrained", sharex=True)
    ratios = [(raw / energy, calibrated / energy)
              for energy, raw, calibrated in zip(nominal, raw_spectra, calibrated_spectra)]
    limit = max(values.max() for pair in ratios for values in pair)
    bins = np.linspace(0, max(1.2, limit), 151)
    for ax, energy, (raw, calibrated) in zip(axes.flat, nominal, ratios):
        ax.hist(raw, bins=bins, histtype="step", color="#276891", label="Raw cluster")
        ax.hist(calibrated, bins=bins, histtype="step", color="#bb572d", label="Calibrated")
        ax.axvline(1, color=".4", linestyle="--", linewidth=1, label="True energy")
        ax.set(title=f"{energy:g} GeV", ylabel="Test events / bin", xlim=(0, bins[-1]))
    axes.flat[0].legend(loc="upper center", fontsize=7)
    fig.supxlabel("Measured or calibrated energy / true energy")
    fig.savefig(output / "energy_before_after.png", dpi=180)
    plt.close(fig)


def plot_resolution(output, nominal, test_peaks, errors):
    means, widths, _ = np.asarray(test_peaks).T
    ratios = widths / means
    params = resolution(nominal, ratios, errors)
    alpha, beta, gamma = params
    x = np.geomspace(nominal.min(), nominal.max(), 200)
    fig, ax = plt.subplots(figsize=(7, 4.5), layout="constrained")
    ax.errorbar(nominal, 100 * ratios, yerr=100 * errors, fmt="o", label="Held-out Gaussian cores")
    ax.plot(x, 100 * model(x, params**2),
            label=f"α = {alpha:.4f} √GeV, β = {beta:.4f}, γ = {gamma:.4f} GeV")
    ax.set(xscale="log", xlabel="True energy [GeV]", ylabel="σ / μ [%]")
    ax.legend()
    fig.savefig(output / "resolution.png", dpi=180)
    plt.close(fig)
    chi2 = np.sum(((ratios - model(nominal, params**2)) / errors)**2)
    print(f"Resolution: alpha={alpha:.6f} sqrt(GeV), beta={beta:.6f}, gamma={gamma:.6f} GeV; "
          f"chi2/ndf={chi2:.2f}/{len(nominal) - len(params)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=OUTPUT / "single.npz")
    parser.add_argument("--output", type=Path, default=OUTPUT / "figures")
    args = parser.parse_args()
    nominal = np.asarray(ENERGIES)
    with np.load(args.input) as arrays:
        fields = ("particle", "beam", "split", "raw_GeV", "total_GeV")
        data = {key: arrays[key] for key in fields}
    scale = energy_scale(data)
    selected = ((data["particle"] == "gamma") & (data["beam"] == "uniform_cone")
                & (data["raw_GeV"] > 0))
    at_energy = [selected & (data["total_GeV"] == value) for value in nominal]
    train = data["split"] == "train"
    test = data["split"] == "test"
    train_peaks = [core(data["raw_GeV"][group & train]) for group in at_energy]
    spectra = [data["raw_GeV"][group & test] for group in at_energy]
    raw_peaks = [core(values) for values in spectra]
    calibrated = [np.polyval(scale, values) for values in spectra]
    rng = np.random.default_rng(42690)
    # Bootstrap held-out events with the v02 training energy scale held fixed.
    fits = [estimate(values, rng, 200) for values in calibrated]
    test_peaks = [fit[:3] for fit in fits]
    replicas = np.asarray([fit[3] for fit in fits])
    mean_errors = replicas[..., 0].std(axis=1, ddof=1)
    ratio_errors = (replicas[..., 1] / replicas[..., 0]).std(axis=1, ddof=1)
    args.output.mkdir(parents=True, exist_ok=True)
    plot_spectra(args.output, nominal, spectra, raw_peaks, calibrated=False)
    plot_spectra(args.output, nominal, calibrated, test_peaks, calibrated=True)
    plot_calibration(args.output, nominal, train_peaks, scale, test_peaks, mean_errors)
    plot_comparison(args.output, nominal, spectra, calibrated)
    plot_resolution(args.output, nominal, test_peaks, ratio_errors)
    print(f"Energy scale: E = {scale[0]:.6f} × raw {scale[1]:+.6f} GeV")
    print(f"Held-out counts: {[len(group) for group in spectra]}")
    print(args.output)


if __name__ == "__main__":
    main()
