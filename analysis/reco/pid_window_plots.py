"""PID distributions and paired plots from pid_windows.py outputs."""
import argparse
import csv
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import numpy as np

from pid_windows import ENERGIES

COLORS = ("#1764a2", "#d45a14", "#00806d")
SPECIES = (r"$\gamma$", r"$e^-$", r"$\pi^+$")
LABELS = {
    "SPD": "SPD [MeV]", "R": r"$E_{\rm PS}/E_{\rm ECAL}$",
    "C13": r"$E_{1\times1}/E_{3\times3}$", "C35": r"$E_{3\times3}/E_{5\times5}$",
    "M3": r"$M_2(3\times3)$ [mm$^2$]", "M5": r"$M_2(5\times5)$ [mm$^2$]",
    "PS": "PS [MeV]", "ECAL": "ECAL [GeV]", "M2": r"$M_2$(all) [mm$^2$]",
    "D": r"$D$(all)", "D3": r"$D(3\times3)$", "D5": r"$D(5\times5)$",
}
# Resolve the central region while explicitly retaining the long tails in the last bin.
LIMITS = dict(SPD=(0,12), R=(0,.20), C13=(0,1), C35=(.8,1), M3=(0,1700), M5=(0,3000),
              PS=(0,900), ECAL=(0,19), M2=(0,6000), D=(0,1), D3=(0,1), D5=(0,1))
PAIRS = [("C13","C35"), ("M3","C35"), ("M5","C35"), ("R","C35"),
         ("C13","M3"), ("M3","M5")]
plt.rcParams.update({"axes.spines.top":False, "axes.spines.right":False,
                     "font.size":11, "axes.labelsize":12, "pdf.fonttype":42})


def decorate(fig, energy, note):
    fig.text(.025,.966, f"{energy} GeV     /     Test sample     /     1,000 per species",
             fontsize=12, weight="bold", color="#163949", va="top")
    fig.legend([Line2D([0],[0],color=c,lw=2.5) for c in COLORS], SPECIES,
               frameon=False, ncol=3, loc="upper right", bbox_to_anchor=(.99,1))
    fig.text(.025,.014,note,fontsize=10,color="#365766")


def histograms(data, keys, cuts, energy):
    fig, axes = plt.subplots(2,3,figsize=(12,6))
    fig.subplots_adjust(left=.07,right=.978,bottom=.14,top=.89,hspace=.54,wspace=.28)
    for ax,key in zip(axes.flat,keys):
        lo,hi = LIMITS[key]
        bins = np.linspace(lo,hi,41)
        for i,color in enumerate(COLORS):
            v = data[key][data["label"]==i]
            counts,_ = np.histogram(np.clip(v,lo,hi),bins)
            assert counts.sum()==1000
            ax.stairs(counts/10,bins,color=color,lw=1.65)
        for t in cuts[key]:
            if lo < t < hi:
                ax.axvline(t,ls="--",color="#233445",lw=1)
        ax.set(yscale="log",xlim=(lo,hi),ylim=(.07,140),xlabel=LABELS[key])
        ax.grid(axis="y",alpha=.15)
    for ax in axes[:,0]:
        ax.set_ylabel("Events per bin [%]")
    decorate(fig,energy,"Dashed lines: pooled single-variable cuts. First and last bins include underflow and overflow.")
    return fig


def scatter(ax, data, x, y, joint):
    # Shuffle once in a reproducible order to avoid drawing any species systematically last.
    order = np.random.default_rng(42690).permutation(len(data["label"]))
    ax.scatter(data[x][order],data[y][order],s=5,alpha=.4,linewidths=0,
               c=np.array(COLORS)[data["label"][order]],rasterized=True)
    for k,axis in ((x,ax.xaxis),(y,ax.yaxis)):
        limit = LIMITS[k][1]
        if k in ("SPD","R","M2","PS"):
            (ax.set_xscale if k==x else ax.set_yscale)("symlog",linthresh=limit/3)
        axis.set_label_text(LABELS[k])
    ax.autoscale_view()
    if (x,y)==("C13","C35"):
        low,high=joint[y]
        upper=joint[x][1]
        ax.add_patch(Rectangle((0,low),upper,high-low,fc="none",ec="#152432",lw=1.4,ls="--"))
        ax.set_xlim(0,1.02)


def joint_plots(data, pairs, joint, energy):
    fig,axes=plt.subplots(2,3,figsize=(12,6),dpi=160)
    fig.subplots_adjust(left=.078,right=.979,bottom=.14,top=.89,hspace=.53,wspace=.32)
    for ax,(x,y) in zip(axes.flat,pairs):
        scatter(ax,data,x,y,joint)
    decorate(fig,energy,"One dot per event. Dashed rectangle: pooled two-ratio selection." if ("C13","C35") in pairs else "One dot per event. Colors indicate true species.")
    return fig


def main(folder, full):
    data=dict(np.load(folder/"events.npz"))
    with (folder/"cuts.csv").open() as stream:
        rows=[r for r in csv.DictReader(stream) if r["scope"]=="pooled"]
    def bounds(r):
        return float(r["low"]),float(r["high"])
    cuts={r["variable"]:bounds(r) for r in rows if r["method"]==r["variable"]}
    cuts["SPD"]=[float(rows[0]["spd"])]
    joint={r["variable"]:bounds(r) for r in rows if r["method"]=="C13+C35"}
    pairs=PAIRS+[p for p in combinations(LABELS,2) if p not in PAIRS and p[::-1] not in PAIRS]
    assert len(pairs)==66
    with PdfPages(folder/"distributions.pdf") as pdf:
        for energy in ENERGIES:
            test=(data["energy"]==energy)&~data["train"]
            group={k:v[test] for k,v in data.items()}
            for i in (0,6):
                fig=histograms(group,list(LABELS)[i:i+6],cuts,energy)
                pdf.savefig(fig)
                if energy==50:
                    fig.savefig(folder/("local.pdf" if i==0 else "controls.pdf"))
                plt.close(fig)
            for i in range(0,66 if full else 6,6):
                fig=joint_plots(group,pairs[i:i+6],joint,energy)
                pdf.savefig(fig)
                if energy==50 and i==0:
                    fig.savefig(folder/"joint.pdf")
                plt.close(fig)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--all-pairs",action="store_true")
    args=parser.parse_args()
    main(args.folder,args.all_pairs)
