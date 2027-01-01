"""Independent overlap tests for the G451 aperture translation."""
import unittest

import numpy as np

from g451_translated_mass import comparisons, deposit, N


class TestAperture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.target = np.array([[127, 129, 125], [127, 130, 125], [128, 129, 126]])
        cls.lookup = np.full((N,)*3, -1, np.int32)
        cls.lookup[tuple(cls.target.T)] = np.arange(len(cls.target))

    def test_mixed_levels_direct_intersection(self):
        # Compare with direct intersection of every input box and each target.
        base = np.indices((7,)*3).reshape(3, -1).T + [125, 127, 123]
        scales = 2**(base.sum(axis=1)%3)
        for shift in (np.zeros(3), [0.325, -.39, .76], [-.5, .875, -.97], [1, -1, 1]):
            totals, ref = np.zeros((2, len(self.target))), np.zeros((2, len(self.target)))
            for scale in (1, 2, 4):
                children = np.indices((scale,)*3).reshape(3, -1).T
                p = (scale*base[scales == scale, None]+children).reshape(-1, 3)
                rho = np.arange(len(p)) % 23 + 1.
                deposit(self.lookup, totals, p, scale, rho, shift)
                for j, low in enumerate(self.target+shift):
                    length = np.minimum(low+1, (p+1)/scale) - np.maximum(low, p/scale)
                    weights = np.maximum(length, 0.).prod(axis=1)
                    ref[:, j] += weights.sum(), weights@rho
            np.testing.assert_allclose(totals[0], 1., atol=2e-14, rtol=0)
            np.testing.assert_allclose(totals, ref, atol=1e-12, rtol=0)

    def test_direction_and_fraction(self):
        # A quarter-cell move to the right admits a quarter of the next leaf.
        totals = np.zeros((2, 3))
        deposit(self.lookup, totals, self.target[0]+np.array([[0, 0, 0], [1, 0, 0]]),
                1, np.array([2., 10.]), [.25, 0, 0])
        np.testing.assert_array_equal(totals[:, 0], [1., 4.])

    def test_reject_unwrapped_periodic_edge(self):
        with self.assertRaises(ValueError):
            deposit(self.lookup, np.zeros((2, 3)), np.zeros((1, 3), dtype=int), 1,
                    np.ones(1), [.5, 0, 0])

    def test_normalize_after_summing(self):
        initial = {"l": np.array([1., 3., 8.]), "q": np.array([1., 2., 9.])}
        data = {m: {k: np.array([1.+d, 2., 16.]) for k, d in zip(("fixed", "l", "q"), (0., 1., -1.))}
                for m in initial}
        result = comparisons(initial, data, np.array([True, True, False]))
        self.assertAlmostEqual(result["q_minus_l_common_shift"]["fixed"], .25)
        self.assertAlmostEqual(result["q_minus_l_individual_shifts"], -1./3.)


if __name__ == "__main__":
    unittest.main()
