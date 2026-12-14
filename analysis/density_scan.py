"""Check a fixed-electron scan against its manifest and the ECAL material budget."""

import argparse
import csv
from pathlib import Path

import numpy as np
import uproot

from inspect_hits import read_events, read_geometry, plt


def measure(base, row):
    path = base / "root" / row["file"]
    x, y, _, _ = read_geometry(path.with_name("cell_geometry.csv"))
    events = read_events(path, len(x) * len(y))
    with path.open("rb") as source, uproot.open(source, use_threads=False) as root:
        if root["metadata"].num_entries != 1:
            raise ValueError(f"{path}: expected one metadata row")
        meta = {k: v[0] for k, v in root["metadata"].arrays(library="np").items()}
        energy = root["events"]["GEN_E"].array(library="np")

    rho = meta["c8h8_density_g_cm3"]
    layers = events["ecal_layers_MeV"]
    if (meta["world_material"] != "G4_Galactic" or meta["detector_version"] != "v01"
            or (meta["nx"], meta["ny"], meta["layer_count"]) != (len(x), len(y), layers.shape[1])
            or (meta["random_seed_1"], meta["random_seed_2"]) != (int(row["seed1"]), int(row["seed2"]))
            or not np.isclose(rho, float(row["density_g_cm3"]), rtol=2e-6)
            or len(energy) != int(row["events"]) or not np.all(events["gen_pdgid"] == 11)
            or not np.allclose(energy, 5000., rtol=0, atol=1e-3)):
        raise ValueError(f"{path}: unexpected detector or beam settings")
    for key, value in zip(("x_mm", "y_mm", "z_mm", "dir_x", "dir_y", "dir_z"),
                          (20.2, -20.2, -5000., 0., 0., 1.)):
        if not np.allclose(events["gen_" + key], value):
            raise ValueError(f"{path}: unexpected {key}")

    profile = layers.mean(axis=0)
    active = layers.sum(axis=1)
    lead = events["absorber_edep_MeV"]
    z = events["active_z_mm"]
    result = dict(density=rho, events=len(active), converter_X0=meta["converter_X0"],
                  absorber_X0=meta["absorber_X0"], active_X0=meta["active_X0"],
                  ecal_X0=meta["ecal_X0"], spd_MeV=events["spd_total_MeV"].mean(),
                  ps_MeV=events["ps_total_MeV"].mean(), active_MeV=active.mean(),
                  sem_MeV=active.std(ddof=1) / np.sqrt(len(active)), absorber_MeV=lead.mean(),
                  active_share=active.sum() / (active + lead).sum(),
                  peak_layer=profile.argmax(), mean_z_mm=np.average(z, weights=profile))
    return result, z, profile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    base = parser.parse_args().directory
    fig, (budget, response, longitudinal) = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
    results = []
    with (base / "manifest.csv").open() as manifest:
        for row in csv.DictReader(manifest):
            item, z, profile = measure(base, row)
            results.append(item)
            longitudinal.plot(z, profile, label=f"{item['density']:.3f}", lw=1.6)
    with (base / "density_scan.csv").open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)

    rho = np.array([r["density"] for r in results])
    pb = np.array([r["absorber_X0"] for r in results])
    slope = np.array([r["active_X0"] for r in results]) / rho
    if not (np.allclose(pb, pb[0]) and np.allclose(slope, slope[0])):
        raise ValueError("Scan points have inconsistent material budgets")
    targets = (np.array([24.05, 24.1, 24.15]) - pb[0]) / slope[0]
    print("Density at 24.05, 24.10, 24.15 X0 [g/cm3]:", targets)
    budget.axhspan(24.05, 24.15, color="#daf0da", label="24.1 rounded to 0.1")
    budget.axhline(24.1, ls="--", color="grey")
    budget.plot(rho, [r["ecal_X0"] for r in results], "o-")
    budget.set(ylabel="ECAL thickness [$X_0$]", xlabel="Density [g/cm³]")
    budget.legend(frameon=False)
    response.errorbar(rho, [r["active_MeV"] for r in results], yerr=[r["sem_MeV"] for r in results],
                      fmt="o-", capsize=4, color="#bf5728")
    response.set(ylabel="Mean active ECAL deposit ± SEM [MeV]", xlabel="Density [g/cm³]")
    longitudinal.legend(title="g/cm³", frameon=False)
    longitudinal.set(xlabel="Active layer centre z [mm]", ylabel="Mean deposit per active layer [MeV]")
    for axis in (budget, response, longitudinal):
        axis.grid(alpha=.18)
        axis.spines[["top", "right"]].set_visible(False)
    fig.suptitle("5 GeV electrons   •   normal incidence at cell 55   •   vacuum world")
    fig.savefig(base / "density_scan.png", dpi=160)


if __name__ == "__main__":
    main()
