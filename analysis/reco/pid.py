"""Train and evaluate the archived 50 GeV PID threshold rules on v02 shards."""

import argparse
import csv
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

from tower_inputs import LOCAL_MANIFEST, MANIFEST_PATHS, OUTPUT, PDG, READOUT, xy_maps

SPECIES = ("gamma", "electron", "piplus")
S_GRID = np.arange(101) / 10
R_LOW = np.arange(25) / 2000
R_HIGH = np.r_[np.arange(20, 81) / 1000, np.inf]


def read_samples(manifest):
    groups = {split: {species: [] for species in SPECIES} for split in ("train", "test")}
    keys, seeds = set(), set()
    with manifest.open(newline="") as stream:
        for row in csv.DictReader(stream):
            species = row["particle"]
            if species not in SPECIES or row["beam"] != "uniform_cone" or float(row["total_GeV"]) != 50:
                continue
            name = row["file"]
            seed = (row["seed1"], row["seed2"])
            if Path(name).name != name or name in keys or seed in seeds:
                raise ValueError("Invalid shard name, duplicate shard or duplicate seeds")
            keys.add(name)
            seeds.add(seed)
            with uproot.open(manifest.parent / "root" / name) as root:
                events = root["events"].arrays([*READOUT, "GEN_pdgid", "GEN_E", "run_id", "event_id"])
            if (len(events) != int(row["events"])
                    or not ak.all((events.GEN_pdgid == PDG[species]) & (abs(events.GEN_E - 50000) < 1e-5))
                    or not ak.all(events.run_id == 0)
                    or not np.array_equal(ak.to_numpy(events.event_id), np.arange(len(events)))):
                raise ValueError(f"Unexpected 50 GeV particle sample in {name}")
            _, spd = xy_maps(events, 66, 100)
            ps = ak.to_numpy(events.RAW_PS_Energy).sum(axis=1)
            ecal = ak.to_numpy(events.RAW_ECAL_Energy).sum(axis=1)
            ratio = np.divide(ps, ecal, out=np.full_like(ps, np.inf), where=ecal > 0)
            groups[row["split"]][species].append(np.column_stack((spd.sum(axis=1), ratio, ecal / 1000)))
    return {split: [np.concatenate(group[species]) for species in SPECIES]
            for split, group in groups.items()}


def optimize(samples, use_ecal, use_ratio):
    low = R_LOW if use_ratio else np.array([0.])
    high = R_HIGH if use_ratio else np.array([np.inf])
    edges = np.unique(np.r_[low, high])
    lo, hi = np.searchsorted(edges, low), np.searchsorted(edges, high)
    # Lower-threshold bins yield exact counts for S < threshold and R < bound.
    digitized = [(np.searchsorted(edges, r, side="right"),
                  np.searchsorted(S_GRID, s, side="right"), c)
                 for s, r, c in (sample.T for sample in samples)]
    best = None
    for ecal_cut in (np.arange(82) / 10 if use_ecal else (0.,)):
        totals, below = [], []
        for (r, s, c), sample in zip(digitized, samples):
            valid = c >= ecal_cut
            shape = (len(edges) + 1, len(S_GRID) + 1)
            hist = np.bincount(r[valid]*shape[1] + s[valid], minlength=np.prod(shape)).reshape(shape)
            cdf = hist.cumsum(axis=0).cumsum(axis=1)
            totals.append((cdf[hi, -1][None, :] - cdf[lo, -1][:, None])/len(sample))
            below.append((cdf[hi, :len(S_GRID)][None, :, :]
                          - cdf[lo, :len(S_GRID)][:, None, :])/len(sample))
        scores = (below[0] + totals[1][..., None] - below[1] + 1 - totals[2][..., None])/3
        i, j, k = np.unravel_index(scores.argmax(), scores.shape)
        if best is None or scores[i, j, k] > best[0] + 1e-12:
            best = (scores[i, j, k], S_GRID[k], low[i], high[j], ecal_cut)
    return best


def evaluate(samples, settings):
    score, spd, low, high, ecal = settings
    counts = []
    for s, r, c in (sample.T for sample in samples):
        predicted = np.where((r >= low) & (r < high) & (c >= ecal), (s >= spd).astype(int), 2)
        counts.append(np.bincount(predicted, minlength=3))
    matrix = np.asarray(counts)
    rates = matrix / matrix.sum(axis=1, keepdims=True)
    return dict(spd_threshold_MeV=spd, ratio_low=low, ratio_high=None if np.isinf(high) else high,
                ecal_threshold_GeV=ecal, train_macro_efficiency=score,
                counts=matrix.tolist(), fractions=rates.tolist(),
                macro_efficiency=float(rates.diagonal().mean()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, help=f"default: {LOCAL_MANIFEST}, with archived dataset fallback")
    parser.add_argument("--output", type=Path, default=OUTPUT / "pid.json")
    args = parser.parse_args()
    manifest = args.manifest
    if manifest is None:
        manifest = next((path for path in MANIFEST_PATHS if path.is_file()), None)
        if manifest is None:
            parser.error(f"No manifest found. Place it at {LOCAL_MANIFEST} or pass --manifest.")
    samples = read_samples(manifest)
    result = dict(labels=SPECIES, zero_ecal={split: [int((s[:, 2] == 0).sum()) for s in groups]
                                           for split, groups in samples.items()})
    for name, use_ecal, use_ratio in (("spd_ratio", False, True), ("spd_ratio_ecal", True, True),
                                      ("spd_ecal", True, False)):
        settings = optimize(samples["train"], use_ecal, use_ratio)
        result[name] = evaluate(samples["test"], settings)
        np.testing.assert_allclose(evaluate(samples["train"], settings)["macro_efficiency"], settings[0])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
