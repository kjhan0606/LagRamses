import unittest
from unittest.mock import patch

import numpy as np

from ngc2403_warp import projection, outer_bound, log_tolerance, angle_deg, warp_bounds


class Warp(unittest.TestCase):
    def test_marginal_not_conditional(self):
        r = np.arange(1., 17.)
        cov = np.exp(-abs(r[:, None]-r)/8)
        gap = np.cos(r)
        y = np.sin(r)
        out = outer_bound(r, cov, y, gap)
        self.assertEqual(out["inner_rank"], 8)
        self.assertEqual(out["binned_rank"], 4)
        y[11:] += 30.
        changed = outer_bound(r, cov, y, gap)
        self.assertAlmostEqual(out["inner_chi2"], changed["inner_chi2"])
        bad = np.linalg.inv(np.linalg.inv(cov)[:11,:11])
        wrong = projection(r[:11], bad, gap[:11]) @ y[:11]
        self.assertGreater(wrong @ wrong, out["inner_chi2"]+1.e-4)

    def test_known_minimum(self):
        t = np.array([[1., -1., 0.], [0., 0., 1.]])
        lo, hi = log_tolerance(t, np.array([3., -1., 0.]), 1.)
        self.assertLessEqual(lo, 1.5+1.e-12)
        self.assertGreaterEqual(hi, 1.5-1.e-12)
        self.assertLess(hi-lo, 1.e-9)
        self.assertEqual(log_tolerance(t, np.zeros(3)), (0.,0.))

    def test_angle_with_edge_on_saturation(self):
        for a in (0., 1., 26., 27., 28., 55.):
            h = np.log10(np.sin(np.deg2rad(min(90.,63+a)))/np.sin(np.deg2rad(63-a)))
            self.assertAlmostEqual(angle_deg(h), a)

    def test_synthetic_pipeline(self):
        r = np.r_[np.linspace(1.,11.9,46),np.linspace(12.,21.,18)]
        q,n = np.sin(r)*.1,np.cos(r)*.05
        speed = 125.+10*np.cos(3*r)
        profiles = [(.5,0.,0.,q,n)]
        with patch("ngc2403_joint_shape.model_profiles",return_value=(r,speed,np.ones(64),profiles)):
            rows = list(warp_bounds(None,None))
        self.assertEqual(len(rows),3)
        for row in rows:
            self.assertEqual(row["binned_rank"],39)
            self.assertGreater(row["angle_lo_deg"],0.)
            self.assertLess(row["angle_hi_deg"]-row["angle_lo_deg"],1.e-6)
