import unittest
import numpy as np
from ngc1744_sky_margin import margin


class MarginTest(unittest.TestCase):
    def test_paired_gap_is_insufficient(self):
        # Both paired gaps are positive. No single threshold works.
        fit = margin([[1],[3]],[[0],[2]],[[1,-.5,-.5]])
        self.assertEqual(fit["status"],"abstain")
        self.assertAlmostEqual(fit["gap_upper_kms"],0)

    def test_single_triplet(self):
        for sign in (1,-1):
            fit = margin([[sign*4],[sign*7]],[[0],[sign*2]],[[1,-.5,-.5]])
            self.assertEqual(fit["status"],"separated")
            self.assertAlmostEqual(fit["gap_lower_kms"],.5)
            self.assertAlmostEqual(fit["gap_upper_kms"],.5)
            self.assertAlmostEqual(fit["strict_per_sample_limit_kms"],.25)
            self.assertAlmostEqual(fit["qumond_above_kms"],.75)

    def test_shared_rings(self):
        # Two triplets each touch zero but their sum is always two.
        a = np.array([[1,-.5,-.5,0],[-.5,1,0,-.5]])
        fit = margin([[2,0],[0,2]],[[0,0]],a)
        self.assertEqual(fit["status"],"separated")
        self.assertAlmostEqual(fit["gap_lower_kms"],.5)
        self.assertAlmostEqual(fit["gap_upper_kms"],.5)
        np.testing.assert_allclose(fit["ring_sum_weights"],[.125,.125,-.125,-.125])

    def test_missing(self):
        self.assertEqual(margin([[]],[[]],np.empty((0,13)))["status"],"no_common_triplets")
        with self.assertRaises(ValueError):
            margin([[1]],[[np.nan]],[[1]])
