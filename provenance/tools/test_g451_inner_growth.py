"""Small deterministic cases for the density control."""
import unittest

import numpy as np
from g451_inner_growth import match, measure


class Checks(unittest.TestCase):
    def pair(self, x, width=0.1, n=2):
        target = np.arange(len(x)) < n
        return [v.tolist() for v in match(np.array(x, float), target, ~target, width)]

    def test_count_before_distance(self):
        # Row 0 must pass its nearest neighbour to row 1.
        self.assertEqual(self.pair([[.07], [0], [.05], [.16]]), [[0, 1], [3, 2]])

    def test_cost_at_fixed_count(self):
        self.assertEqual(self.pair([[.04], [.08], [.09], [.02]]), [[0, 1], [3, 2]])

    def test_common_matches(self):
        self.assertEqual(self.pair([[0, 0], [.4, .1], [0, .2], [.5, .2]]), [[1], [3]])

    def test_no_reuse(self):
        self.assertEqual(self.pair([[0], [.01], [.009]]), [[1], [2]])

    def test_no_support(self):
        self.assertEqual(self.pair([[0], [.4], [.2]]), [[], []])

    def test_exclusion(self):
        select = np.array([True, False])
        with self.assertRaises(ValueError):
            match(np.array([[0], [1]]), select, select, .1)

    def test_mass_ratio(self):
        start = np.array([[1, 3], [3, 1]], dtype=float)
        end = {"fixed": np.array([[2, 2], [3, 1]], dtype=float)}
        self.assertEqual(measure(start, end, [0, 1])["growth_pct"]["fixed"], [25., -25.])
        self.assertIsNone(measure(start, end, []))


if __name__ == "__main__":
    unittest.main()
