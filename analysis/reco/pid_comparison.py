"""Draw the four EM selections with common thresholds for the bilingual talk."""
import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from pid_window_plots import COLORS, LABELS, SPECIES, ENERGIES

PAIR = "M3+PS3min"
RATIOS = "C13+C35"


def panel(ax, data, cuts, method):
    rule = cuts[method]
    if method in ("PSmin", "M3"):
        bins = np.linspace(0, 2000, 51) if method == "M3" else np.r_[0, np.geomspace(1, 1300, 44)]
        for i, color in enumerate(COLORS):
            counts, _ = np.histogram(data[method][data["label"] == i], bins)
            np.testing.assert_equal(counts.sum(), (data["label"] == i).sum())
            ax.stairs(100*counts/counts.sum(), bins, color=color, lw=1.8)
        lo, hi = rule[method]
        ax.set(xlim=(0, bins[-1]), ylim=(0, 32), ylabel="Events per bin [%]",
               xlabel=LABELS["PS" if method == "PSmin" else method])
        if method == "PSmin":
            ax.set_xscale("symlog", linthresh=1)
        ax.axvspan(lo, min(hi, bins[-1]), color="#bed4ee", alpha=.35)
        for t in (lo, hi):
            if np.isfinite(t):
                ax.axvline(t, ls="--", color="#193547")
        ax.set_ylim(0, max(max(p.get_data().values) for p in ax.patches if hasattr(p, 'get_data'))*1.12)
    else:
        x, y = ("M3", "PS3min") if method == PAIR else ("C13", "C35")
        order = np.random.default_rng(42).permutation(len(data[x]))
        ax.scatter(data[x][order], data[y][order], s=6, alpha=.45, linewidths=0,
                   c=np.asarray(COLORS)[data["label"][order]], rasterized=True)
        if method == PAIR:
            ax.set_yscale("symlog", linthresh=2)
            ax.set(xlim=(0, 2000), ylim=(0, 1300), ylabel=r"$E_{\rm PS}(3\times3)$ [MeV]")
        else:
            ax.set(xlim=(.15, 1.02), ylim=(.43, 1.025), ylabel=LABELS[y])
        ax.set_xlabel(LABELS[x])
        left, right = rule[x]
        low, high = rule[y]
        left, high = max(left, 0), min(high, 1400)
        ax.add_patch(Rectangle((left, low), right-left, high-low, fill=False,
                               color="#193547", lw=1.6, ls="--"))
    ax.grid(alpha=.13)


def main(folder):
    data = dict(np.load(folder/"events.npz"))
    cuts = {}
    with (folder/"cuts.csv").open() as stream:
        for r in csv.DictReader(stream):
            if r["scope"] == "pooled":
                cuts.setdefault(r["method"], {})[r["variable"]] = float(r["low"]), float(r["high"])
    legend = [Line2D([], [], color=c, lw=3) for c in COLORS]
    with PdfPages(folder/"four.pdf") as pdf:
        for energy in (0, *ENERGIES):
            mask = ~data["train"] & ((data["energy"] == energy) if energy else True)
            group = {k: v[mask] for k, v in data.items()}
            if energy:
                fig, axes = plt.subplots(2, 2, figsize=(11, 6), dpi=160)
                fig.subplots_adjust(left=.085, right=.98, top=.89, bottom=.11, hspace=.44, wspace=.25)
                fig.text(.08, .94, f"{energy} GeV     /     1,000 per species", weight="bold")
                fig.legend(legend, SPECIES, ncol=3, frameon=False, loc="upper right")
            for i, method in enumerate(("PSmin", "M3", PAIR, RATIOS)):
                if not energy:
                    fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=180)
                    fig.subplots_adjust(left=.16, right=.965, top=.86, bottom=.16)
                    fig.legend(legend, SPECIES, ncol=3, frameon=False, loc="upper center")
                else:
                    ax = axes.flat[i]
                panel(ax, group, cuts, method)
                if not energy:
                    pdf.savefig(fig)
                    plt.close(fig)
            if energy:
                pdf.savefig(fig)
                plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    main(parser.parse_args().folder)
