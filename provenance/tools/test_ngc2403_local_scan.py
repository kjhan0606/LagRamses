import unittest
from unittest.mock import patch

import numpy as np

from ngc2403_local_scan import assess, directions, local_scan, maxima


class LocalScan(unittest.TestCase):
    def test_known_maximum_laws(self):
        one = np.array([[1., 0.]])
        duplicate = np.vstack([one, -one, one])
        a = maxima(one, np.eye(2), 30001, 17)
        np.testing.assert_allclose(maxima(duplicate, np.eye(2), len(a), 17), a)
        b = maxima(np.eye(2), np.eye(2), len(a), 17)
        self.assertAlmostEqual(np.mean(a < 1.96), .95, delta=.005)
        self.assertAlmostEqual(np.mean(b < 1.96), .95**2, delta=.007)
        with self.assertRaises(AssertionError):
            maxima(one*2, np.eye(2), 10, 1)

    def test_overlap_and_sign(self):
        r = np.linspace(1., 9., 64)
        q, n = np.sin(r), np.cos(r)
        cov = .4*np.eye(64)+.6*np.exp(-abs(r[:,None]-r))
        f, info = directions(r, [(.5,0.,0.,q,n),(.5,.15,0.,q,n)], cov)
        np.testing.assert_allclose(f @ (q-n), [m["template_distance"] for m in info], atol=1.e-12)
        np.testing.assert_allclose(f @ np.log10(r), 0., atol=1.e-12)
        np.testing.assert_allclose(np.diag(f @ cov @ f.T), 1., atol=1.e-12)
        self.assertTrue(all(m["width_kpc"] in (2.,4.) for m in info))
        self.assertEqual(sum(m["template_ds"]!=0 for m in info), 4)
        with self.assertRaises(ValueError):
            directions(r, [(.5,0.,0.,q,q)], cov)

    def test_composite_null_and_ties(self):
        nulls = {("Q",.5,None,None):np.array([2.,0.]), ("Q",.7,None,None):np.zeros(2),
                 ("N",.5,0.,0.):np.array([0.,-4.])}
        a,b,c = assess(np.eye(2), [{},{}], np.array([1.,2.,3.]), np.zeros(2), nulls)
        self.assertEqual(a["signed_z"], -2.)
        self.assertEqual(a["scan_tail"], .75)
        self.assertEqual(a["family_tail"], b["family_tail"])
        self.assertEqual(b["family_tail"], 1.)
        self.assertEqual(c["family_tail"], .25)

    def test_all_covariance_cases(self):
        r = np.linspace(1., 9., 64)
        profiles = [(ml,ds,dc,np.sin(r)*ml,np.cos(r)+ds+dc)
                    for ml in (.29,.41,.5,.7) for ds in (-.15,0.,.15) for dc in (-.11,0.,.11)]
        mock = (r, np.full(64, 100.), np.ones(64), profiles)
        with patch("ngc2403_local_scan.model_profiles",return_value=mock):
            rows = list(local_scan(None,None,draws=100))
        self.assertEqual(len(rows), 120)
        self.assertTrue(all(0 < row["scan_tail"] <= row["family_tail"] <= 1 for row in rows))
