"""Produce small arrays of shower observables from the v01 single-particle runs."""
import csv
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

DATA = Path('output/production/20261214-v01')
OUT = Path('output/reco/energy')
FIG = Path('docs/reco/figures')
ENERGIES = [1, 2, 5, 10, 50, 100, 200, 300]


def single_cluster(plane, cells):
    # The local window is clipped, never wrapped, at detector edges.
    seed = plane.argmax(axis=1)
    ix, iy = cells['ix'], cells['iy']
    mask = ((abs(ix[None, :] - ix[seed, None]) <= 1)
            & (abs(iy[None, :] - iy[seed, None]) <= 1))
    return seed, plane * mask


def reconstruct(ps, ecal, spd, cells):
    seed, window = single_cluster(ps + ecal, cells)
    total = window.sum(axis=1)
    result = dict(seed=np.where(total > 0, seed, -1), raw=total / 1000,
                  spd=spd.sum(axis=1), ps=ps.sum(axis=1), ecal=ecal.sum(axis=1))
    for axis in 'xy':
        weighted = (window * cells[f'{axis}_center_mm']).sum(axis=1)
        result[axis] = np.divide(weighted, total, out=np.full_like(total, np.nan), where=total > 0)
    return result


def extract(path, cells, pdg, energy):
    chunks = []
    columns = ['run_id', 'event_id', 'GEN_pdgid', 'GEN_E', 'GEN_px', 'GEN_py', 'GEN_pz',
               'GEN_x_init', 'GEN_y_init', 'GEN_z_init',
               'RAW_PS_Energy', 'RAW_SPD_Energy', 'RAW_ECAL_Energy']
    with path.open('rb') as source, uproot.open(source, use_threads=False) as root:
        meta = root['metadata'].arrays(library='np')
        for key, value in [('nx', 10), ('ny', 10), ('layer_count', 66), ('c8h8_density_g_cm3', .964)]:
            if not np.allclose(meta[key], value, rtol=0, atol=1e-6):
                raise ValueError(f'{path}: incompatible {key}')
        for t in root['events'].iterate(columns, step_size=250, library='ak'):
            if not ak.all((t.GEN_pdgid == pdg) & (abs(t.GEN_E - 1000 * energy) < 1e-5)
                          & (t.GEN_pz > 0)):
                raise ValueError(f'{path}: inconsistent truth')
            ps, spd, ecal = [ak.to_numpy(t[f'RAW_{key}_Energy']) for key in ('PS', 'SPD', 'ECAL')]
            if any(not np.isfinite(a).all() or a.min() < 0 for a in (ps, spd, ecal)):
                raise ValueError('Invalid deposits')
            ecal = ecal.reshape(len(t), 66, 100).sum(axis=1)
            obs = reconstruct(ps, ecal, spd, cells)
            for axis in 'xy':
                slope = t['GEN_p' + axis] / t.GEN_pz
                obs[axis + '0'] = ak.to_numpy(t['GEN_' + axis + '_init'] - t.GEN_z_init * slope)
                obs[axis + '_slope'] = ak.to_numpy(slope)
            obs.update(run_id=ak.to_numpy(t.run_id), event_id=ak.to_numpy(t.event_id))
            chunks.append(obs)
    data = {k: np.concatenate([part[k] for part in chunks]) for k in chunks[0]}
    ids = np.column_stack([data['run_id'], data['event_id']])
    if len(ids) != 2000 or len(np.unique(ids, axis=0)) != len(ids):
        raise ValueError(f'{path}: check number of entries and event keys')
    # Even event IDs for fitting. Each run contributes half its rows.
    data['train'] = data['event_id'] % 2 == 0
    if data['train'].sum() != 1000:
        raise ValueError('Expected 1000 calibration events per sample')
    return data


def main():
    OUT.mkdir(exist_ok=True, parents=True)
    cells = np.genfromtxt(DATA / 'root/cell_geometry.csv', delimiter=',', names=True)
    if not (np.array_equal(cells['cell_id'], np.arange(100))
            and np.array_equal(cells['ix'] + 10*cells['iy'], cells['cell_id'])):
        raise ValueError('Unexpected cell order')
    with (DATA / 'manifest.csv').open() as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        species, energy = row['particle'], int(row['total_GeV'])
        if species == 'pi0':
            continue
        pdg = {'gamma': 22, 'electron': 11, 'piplus': 211}[species]
        data = extract(DATA / 'root' / row['file'], cells, pdg, energy)
        np.savez(OUT / f'{species}_{energy}.npz', **data)
        print(species, energy, len(data['raw']), np.percentile(data['raw'], [0, 16, 50, 84, 100]),
              'zero ECAL', np.sum(data['ecal'] == 0), flush=True)


if __name__ == '__main__':
    main()
