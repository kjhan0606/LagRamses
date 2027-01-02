"""Small analytic fixtures only."""
import unittest

import numpy as np

from g451_plane_gravity import RADII, fields, summarize
from ramses_snapshot_units import M_PER_KPC, expansion_kinematics


class JointTests(unittest.TestCase):
    def setUp(self):
        self.v = np.ones((2, 3, 3, 3))
        self.v[1] *= -1.
        self.ok = np.ones(self.v.shape[:-1], dtype=bool)
        self.w = np.array([.25, .25, .5])

    def report(self):
        return summarize(self.v, self.ok, self.w, [2., 1.], [.25, .25])

    def test_homogeneous_matter(self):
        h, bg = expansion_kinematics(0.1, 70., 1., 0., 0.)
        rel, ratio = fields(0.*self.v, [h, h], [bg, bg])
        np.testing.assert_allclose(ratio, .5)
        np.testing.assert_allclose(rel[0, :, 0, 0], .5*(1000*h)**2*RADII/M_PER_KPC)

    def test_background_sign_and_order(self):
        joint = self.report()["joint"]
        for k in ("pec_l_in_q_out", "rel_both_in", "rel_l_gt_q", "normalized_l_lt_q"):
            self.assertEqual(joint[k], {"full": 1., "stable": 1.})
        self.assertEqual(joint["rel_opposite"]["full"], 0.)

    def test_different_planes_fail_different_radii(self):
        for i in range(3):
            self.v[1, i, i] = 1.
        self.assertEqual(self.report()["joint"]["pec_opposite"]["full"], 0.)

    def test_zero_unresolved_and_offset(self):
        self.v[1, 0, 0] = 0.
        self.ok[0, 2, 1] = False
        self.v[1, 1, 2, 2] = 1.
        report = self.report()
        self.assertEqual(report["unresolved"], .25)
        self.assertEqual(report["joint"]["pec_l_in_q_out"], {"full": .5, "stable": 0.})
        self.assertEqual(report["joint"]["rel_both_in"]["stable"], .75)

    def test_no_joint_resolution(self):
        self.ok[0, 0] = False
        with self.assertRaises(ValueError):
            self.report()

    def test_bad_data(self):
        self.v[0, 0, 0, 0] = np.nan
        with self.assertRaises(ValueError):
            self.report()

    def test_weight_normalization(self):
        self.w *= 2.
        with self.assertRaises(AssertionError):
            self.report()
