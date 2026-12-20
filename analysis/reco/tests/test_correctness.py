"""Synthetic regressions for shared v01/v02 reconstruction primitives."""

import unittest

import awkward as ak
import numpy as np

from energy_fit import calibrate, core
from energy_inputs import reconstruct, single_cluster
from pi0_clusters import find_pairs, truth
from pi0_mass import mass
from v02_calibration import energy_coordinate
from v02_inputs import cluster_observables, xy_maps


class Correctness(unittest.TestCase):
    def test_all_cells_and_layers(self):
        cells = np.zeros(100, dtype=[("ix", int), ("iy", int),
            ("x_center_mm", float), ("y_center_mm", float)])
        ix, iy = np.arange(100) % 10, np.arange(100) // 10
        cells["ix"], cells["iy"] = ix, iy
        centers = 40.4 * np.column_stack((ix - 4.5, 4.5 - iy))
        cells["x_center_mm"], cells["y_center_mm"] = centers.T
        ps = np.eye(100)
        ecal = np.zeros((100, 66, 100))
        for layer in range(66):
            ecal[:, layer, :] = np.eye(100)
        events = ak.Array({
            "RAW_PS_Energy": ps, "RAW_SPD_Energy": ps*0,
            "RAW_ECAL_Energy": ecal.reshape(100, 6600),
        })
        plane, spd = xy_maps(events, 66, 100)
        seed, window = single_cluster(plane, cells)
        np.testing.assert_array_equal(seed, np.arange(100))
        np.testing.assert_array_equal(window, 67*np.eye(100))
        result = cluster_observables(window, centers, np.zeros((100, 2)))
        old = reconstruct(ps, ecal.sum(axis=1), spd, cells)
        np.testing.assert_allclose(result["xy_mm"], centers)
        np.testing.assert_allclose(result["xy_mm"], np.column_stack((old["x"], old["y"])))
        np.testing.assert_allclose(result["raw_GeV"], .067)

    def test_plateau_boundaries_and_energy(self):
        grid = np.zeros((5, 100))
        grid[0, [44, 45]] = 100
        grid[1, [44, 45]] = [101, 100]
        grid[2, [9, 10]] = [200, 100]
        grid[3, [0, 1, 2]] = [120, 40, 100]
        for merge, expected in ((False, [44, 45]), (True, [44, -1])):
            seeds, weights, _ = find_pairs(grid, merge_plateaus=merge)
            np.testing.assert_array_equal(seeds, [expected, [44,-1], [9,10], [0,2], [-1,-1]])
            assert ((weights >= 0) & (weights <= 1)).all()
            np.testing.assert_allclose((weights*grid[:, None]).sum(axis=(1, 2)), grid.sum(axis=1))
            self.assertAlmostEqual(weights[3, 0, 1], 120/220)

    def test_plateau_recentering_and_warning(self):
        grid = np.zeros((3, 100))
        grid[0, [44, 45, 46]] = 120
        grid[1, [44, 45, 46, 47]] = [120, 120, 120, 130]
        grid[2, [44, 45, 46, 47]] = 120
        with self.assertLogs("pi0_clusters", level="WARNING") as logs:
            seeds, weights, _ = find_pairs(grid, source="sample.root", event_ids=[10, 11, 12])
        np.testing.assert_array_equal(seeds, [[45, -1], [47, -1], [45, -1]])
        np.testing.assert_allclose((weights * grid[:, None]).sum(axis=(1, 2)), [360, 250, 360])
        self.assertEqual(len(logs.output), 1)
        self.assertIn("sample.root event 12: equal-height plateau spans 4x1 cells", logs.output[0])

    def test_physical_inputs(self):
        directions = np.array([[[1., 0, 0], [-1., 0, 0]]])
        np.testing.assert_allclose(mass(np.array([[3., 3.]]), directions), [6.])
        for energies, vectors in [([[-3, -3]], directions), ([[3, np.nan]], directions),
                                  ([[3, 3]], directions*2)]:
            with self.assertRaises(ValueError):
                mass(np.array(energies), vectors)
        assert np.isnan(energy_coordinate(np.array([0., -1., np.inf]), (1, 5))).all()

    def test_truth_other_than_10gev(self):
        t = ak.Array(dict(GEN_decay_pdgid=[[22,22]], GEN_decay_E=[[5,5]],
                          GEN_decay_px=[[3,-3]], GEN_decay_py=[[-.0,0]], GEN_decay_pz=[[4,4]],
                          GEN_E=[10], GEN_px=[0], GEN_py=[0], GEN_pz=[8],
                          GEN_x_init=[0], GEN_y_init=[0], GEN_z_init=[-5000]))
        result = truth(t)
        np.testing.assert_allclose(result["true_xy"][0, :, 0], [3750, -3750])
        np.testing.assert_allclose(mass(result["true_energy"], result["true_p"]/5), [6])

    def test_energy_fits(self):
        rng = np.random.default_rng(185)
        values = rng.normal(5, .3, 10000)
        for data in (values, values[(values > 4.6) & (values < 5.4)],
                     np.r_[values, np.repeat(1., 300)]):
            peak, width, _ = core(data)
            self.assertAlmostEqual(peak, 5., delta=.03)
            self.assertGreater(width, 0)
        for data in ([], [1, 2], [1]*10, [np.inf]*10):
            with self.assertRaises(ValueError):
                core(data)
        np.testing.assert_allclose(calibrate([1,2,3], [.5,1,1.5], [.1,.1,.1]), [2,0], atol=1e-12)
        for peak, errors in [([3,2,1], [.1,.1,.1]), ([1,2,3], [0,.1,.1]), ([1,2,np.nan],[.1,.1,.1])]:
            with self.assertRaises(ValueError):
                calibrate([1,2,3], peak, errors)


if __name__ == "__main__":
    unittest.main()
