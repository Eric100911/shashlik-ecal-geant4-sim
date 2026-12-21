import unittest

import numpy as np

from pi0_clusters import PITCH
from pid_windows import features, passes, window


class PIDWindows(unittest.TestCase):
    def test_local_centroids(self):
        plane = np.zeros((2, 100))
        plane[:, [44, 45, 46]] = [6, 3, 1]
        plane[1, 99] = 5
        values = features(plane)
        np.testing.assert_allclose(values["M3"], 2/9*PITCH**2)
        np.testing.assert_allclose(values["M5"], .45*PITCH**2)
        np.testing.assert_allclose(values["D5"], .46)
        self.assertGreater(values["M2"][1], values["M2"][0])

    def test_corner(self):
        plane = np.zeros((1, 100))
        plane[0, [0, 1, 2, 9, 99]] = [6, 3, 1, 4, 4]
        values = features(plane)
        np.testing.assert_allclose(values["C13"], 2/3)
        np.testing.assert_allclose(values["C35"], .9)

    def test_ties_and_joint_boundaries(self):
        x = np.array([0, 1, 1, 2, 3, 3])
        rule = window(x, np.array([2, 0, 1, 1, 0, 2]))
        self.assertEqual(rule, (1, 3))
        mask = passes({"x": x, "z": x[::-1]}, {"x": rule, "z": (-np.inf, 3)})
        np.testing.assert_array_equal(mask, [False, False, True, True, False, False])

    def test_ps_window_uses_combined_center(self):
        plane = np.zeros((1, 100))
        plane[0, [44, 45, 99]] = [10, 4, 8]
        ps = np.zeros_like(plane)
        ps[0, [44, 45, 99]] = [1, 2, 8]
        np.testing.assert_array_equal(features(plane, ps)["PS3min"], [3])

    def test_lower_only_preserves_upper_tail(self):
        x = np.arange(6)
        labels = np.array([2, 0, 0, 1, 1, 2])
        self.assertEqual(window(x, labels, lower_only=True), (1, np.inf))
        self.assertEqual(window(x, labels), (1, 5))

    def test_ps_outer_ring_and_distant_cell(self):
        plane = np.zeros((1, 100))
        plane[0, [44, 45, 46, 47]] = [10, 4, 7, 8]
        values = features(plane, plane)
        np.testing.assert_array_equal(values["PS3min"], [14])
        np.testing.assert_array_equal(values["PS5min"], [21])
