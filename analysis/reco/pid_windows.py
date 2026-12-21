"""Compare local shower shapes and energy ratios in the five-energy PID sample."""
import argparse
import csv
from itertools import combinations
from pathlib import Path

import awkward as ak
import numpy as np
import uproot
from uproot.source.file import MemmapSource

from pi0_clusters import CELL_INDEX, PITCH
from pid import SPECIES, S_GRID
from tower_inputs import PDG, READOUT, xy_maps

ENERGIES = (5, 10, 20, 50, 100)
SHAPES = ("R", "C13", "C35", "M3", "M5", "D3", "D5")
SINGLES = (*SHAPES, "M2", "D", "PS", "ECAL")
METHODS = ([(k,) for k in SINGLES] + list(combinations(SHAPES, 2))
           + [(k, "ECAL") for k in ("M2", "M3", "M5")]
           + [("C13", "C35", "R"), ("C13", "M3", "D3"), ("M3", "C13", "D3"),
              ("PSmin",), ("PS3min",), ("M3", "PS3min"), ("C13", "M3", "D3", "PS3min"),
              ("C13", "C35", "PSmin")])
PS_CUTS = ("PSmin", "PS3min", "PS5min")
for inputs in [(), ("C13",), ("C35",), ("M3",), ("M5",), ("D3",), ("D5",),
               ("C13", "C35"), ("C35", "M3"), ("C35", "M5"), ("M3", "M5")]:
    for ps in PS_CUTS:
        if inputs + (ps,) not in METHODS:
            METHODS.append(inputs + (ps,))
        if inputs == ("C13", "C35"):
            METHODS.append((ps,) + inputs)


def divide(x, y):
    return np.divide(x, y, out=np.full_like(y, np.nan, dtype=float), where=y > 0)


def shape(deposits):
    """Recompute the centroid within each window. M is in mm²."""
    total = deposits.sum(axis=1)
    x, y = CELL_INDEX.T
    dx = x - divide(deposits @ x, total)[:, None]
    dy = y - divide(deposits @ y, total)[:, None]
    moment = divide((deposits * (dx**2 + dy**2)).sum(1), total) * PITCH**2
    return total, moment, divide((deposits**2).sum(1), total**2)


def features(plane, ps_cells=None):
    peak = plane.argmax(axis=1)
    radius = abs(CELL_INDEX - CELL_INDEX[peak, None]).max(axis=2)
    three, m3, d3 = shape(plane * (radius <= 1))
    five, m5, d5 = shape(plane * (radius <= 2))
    _, m, d = shape(plane)
    values = dict(C13=divide(plane.max(1), three), C35=divide(three, five),
                M2=m, M3=m3, M5=m5, D=d, D3=d3, D5=d5)
    if ps_cells is not None:
        values["PS3min"] = (ps_cells * (radius <= 1)).sum(1)
        values["PS5min"] = (ps_cells * (radius <= 2)).sum(1)
    return values


def read(manifest):
    chunks = []
    seen = set()
    with manifest.open() as stream:
        for row in csv.DictReader(stream):
            name = row["file"]
            species, beam = row["particle"], int(row["total_GeV"])
            train = int(row["shard"]) % 2 == 0
            if name in seen or row["split"] != ("train" if train else "test"):
                raise ValueError(name)
            seen.add(name)
            with uproot.open(manifest.parent/"root"/name, handler=MemmapSource, use_threads=False) as f:
                t = f["events"].arrays([*READOUT, "GEN_pdgid", "GEN_E", "event_id", "run_id"])
            if not (ak.all(t.GEN_pdgid == PDG[species]) and ak.all(abs(t.GEN_E-beam*1000) < 1e-5)
                    and ak.all(t.run_id == 0) and np.array_equal(t.event_id.to_numpy(), np.arange(int(row["events"])))):
                raise ValueError(name)
            plane, spd = xy_maps(t, 66, 100)
            ps_cells = t.RAW_PS_Energy.to_numpy()
            ps = ps_cells.sum(1)
            ec = t.RAW_ECAL_Energy.to_numpy().sum(1)
            chunks.append(dict(energy=np.full(len(t), beam), label=np.full(len(t), SPECIES.index(species)),
                               train=np.full(len(t), train), SPD=spd.sum(1), PS=ps, PSmin=ps, ECAL=ec/1000,
                               R=divide(ps, ec), **features(plane, ps_cells)))
    data = {k: np.concatenate([c[k] for c in chunks]) for k in chunks[0]}
    if len(data["label"]) != 30000 or any(not np.isfinite(v).all() for v in data.values()):
        raise ValueError("Check sample size and denominators")
    return data


def window(x, y, lower_only=False):
    """Maximize the sum of EM acceptance and pion rejection for equal class counts."""
    u, index = np.unique(x, return_inverse=True)
    score = np.r_[0, np.bincount(index, weights=np.where(y == 2, -2, 1)).cumsum()]
    stop = len(u) if lower_only else np.argmax(score - np.minimum.accumulate(score))
    start = np.argmin(score[:stop+1])
    return (-np.inf if start == 0 else u[start] if start < len(u) else np.inf,
            u[stop] if stop < len(u) else np.inf)


def passes(data, rule):
    return np.logical_and.reduce([(data[k] >= lo) & (data[k] < hi)
                                  for k, (lo, hi) in rule.items()])


def fit(data, train, keys):
    rule = {k: (-np.inf, np.inf) for k in keys}
    for _ in range(6):
        previous = rule.copy()
        for k in keys:
            rule[k] = (-np.inf, np.inf)
            keep = train & passes(data, rule)
            rule[k] = window(data[k][keep], data["label"][keep], k == "ECAL" or k in PS_CUTS)
        if previous == rule:
            break
    return rule


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def compare_reference(results, path):
    def key(row):
        return row["scope"], int(row["energy"]), row["method"]
    index = {key(r): r for r in results}
    with path.open() as source:
        rows = list(csv.DictReader(source))
    if len({key(r) for r in rows}) != 80 or len(rows) != 80:
        raise ValueError("Expected 80 archived matrices")
    for row in rows:
        current = index[key(row)]
        for i, j in np.ndindex(3, 3):
            field = f"n{i}{j}"
            if int(row[field]) != current[field]:
                raise ValueError((key(row), field))
    print("Reproduced all 80 archived confusion matrices")


def evaluate(data, out, reference=None):
    y, beam, train = (data[k] for k in ("label", "energy", "train"))
    for energy in ENERGIES:
        for split in (train, ~train):
            np.testing.assert_array_equal(np.bincount(y[split & (beam == energy)]), [1000]*3)
    cuts, results = [], []
    for scope in (0, *ENERGIES):
        use = train & ((beam == scope) if scope else True)
        counts = [np.searchsorted(np.sort(data["SPD"][use & (y == i)]), S_GRID) for i in (0, 1)]
        t = S_GRID[np.argmax(counts[0]-counts[1])]
        for keys in METHODS:
            name = "+".join(keys)
            rule = fit(data, use, keys)
            em = passes(data, rule)
            pred = np.where(em, (data["SPD"] >= t).astype(int), 2)
            for k, (lo, hi) in rule.items():
                cuts.append(dict(scope=scope or "pooled", method=name, variable=k, low=lo, high=hi, spd=t))
            for energy in ((scope,) if scope else ENERGIES):
                test = ~train & (beam == energy)
                matrix = np.bincount(3*y[test] + pred[test], minlength=9).reshape(3, 3)
                eff = matrix[:2, :2].sum()/2000
                reject = matrix[2, 2]/1000
                results.append(dict(scope="local" if scope else "pooled", energy=energy, method=name,
                                    em=eff, reject=reject, balanced=(eff+reject)/2, macro=matrix.trace()/3000,
                                    **{f"n{i}{j}": matrix[i,j] for i,j in np.ndindex(3,3)}))
    if reference:
        compare_reference(results, reference)
    write(out/"cuts.csv", cuts)
    write(out/"metrics.csv", results)
    means = []
    for keys in METHODS:
        name = "+".join(keys)
        vals = dict(method=name)
        for scope in ("pooled", "local"):
            rows = [r for r in results if r["method"] == name and r["scope"] == scope]
            for key in ("em", "reject", "balanced", "macro"):
                vals[scope+"_"+key] = np.mean([r[key] for r in rows])
        means.append(vals)
    write(out/"means.csv", means)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--reference", type=Path, help="Archived five.csv")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    data = read(args.manifest)
    np.savez_compressed(args.out/"events.npz", **data)
    evaluate(data, args.out, args.reference)
