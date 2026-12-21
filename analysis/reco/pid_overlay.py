"""Measure the effect of another photon on the shapes at fixed reconstructed centers."""
import argparse
from pathlib import Path

import numpy as np

from pi0_clusters import CELL_INDEX, HALF, PITCH, THRESHOLD, find_pairs
from pid_windows import shape, write


def compare(single):
    valid = ((single["particle"] == "gamma") & (single["split"] == "test")
             & np.isin(single["total_GeV"], [1, 2, 5, 10])
             & (abs(single["true_xy"]) < HALF).all(1))
    ids = np.flatnonzero(valid)
    np.random.default_rng(42690).shuffle(ids)
    ids = ids[:len(ids)//2*2].reshape(-1, 2)
    parts = single["plane_mev"][ids]
    plane = parts.sum(1)
    seed, w3, _ = find_pairs(plane)
    keep = (seed >= 0).all(1) & ((plane[:, None]*w3).sum(2) >= THRESHOLD).all(1)
    seed, w3, plane, parts, truth = [x[keep] for x in (seed, w3, plane, parts, single["true_xy"][ids])]
    xy = (CELL_INDEX[seed]-4.5)*[PITCH, -PITCH]
    d = np.linalg.norm(xy[:, :, None]-truth[:, None], axis=-1)
    flip = np.maximum(d[:, 0, 0], d[:, 1, 1]) > np.maximum(d[:, 0, 1], d[:, 1, 0])
    parts = np.where(flip[:, None, None], parts[:, ::-1], parts)
    delta = CELL_INDEX-CELL_INDEX[seed, None]
    dist = (delta**2).sum(3)
    h = np.take_along_axis(plane, seed, 1)
    frac = h/h.sum(1, keepdims=True)
    split = np.where(dist == dist[:, ::-1], frac[:, :, None], dist < dist[:, ::-1])
    radius = abs(delta).max(3)
    shared = ((radius <= 2).all(1)*plane).sum(1) > 0
    print(f"{len(seed)} pairs, {shared.sum()} with shared 5x5 deposits")
    values = {}
    for side in (3, 5, 0):  # 0 denotes the entire plane
        win = radius <= (side//2 if side else 9)
        weights = np.where(win.all(1)[:, None], split, win)
        np.testing.assert_allclose(weights.sum(1), win.any(1))
        if side == 3:
            np.testing.assert_allclose(weights, w3)
        maps = {"isolated": parts*win, "raw": plane[:, None]*win}
        if side:
            maps["nearest"] = plane[:, None]*weights
        for name, deposits in maps.items():
            total, moment, _ = shape(deposits[shared].reshape(-1, 100))
            if not (total > 0).all():
                raise ValueError("empty reference window")
            values[name, side] = total
            values[name, f"M{side or 'all'}"] = moment
    for name in ("isolated", "raw", "nearest"):
        values[name, "C35"] = values[name, 3]/values[name, 5]
    rows = []
    for (name, key), val in values.items():
        if isinstance(key, str) and name != "isolated":
            err = abs(val-values["isolated", key])
            rows.append(dict(variable=key, method=name, n=len(err), mae=err.mean(),
                             median=np.median(err), p90=np.percentile(err, 90)))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("single", type=Path)
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    with np.load(args.single) as sample:
        write(args.csv, compare(sample))
