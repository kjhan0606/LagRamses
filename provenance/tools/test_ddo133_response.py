import unittest

import numpy as np

from ddo133_response import (PEAK, R, TRIP, bend, extrema, alternatives,
                             transform, changes)


class Response(unittest.TestCase):
    def test_curvature(self):
        v = 24.*(R/R[0])**.4
        np.testing.assert_allclose(bend(v),0.,atol=2.e-15)
        v[3] *= 10**.025
        self.assertAlmostEqual(bend(v)[PEAK],.05)
        np.testing.assert_allclose(bend(v*3),bend(v),atol=2.e-15)
        v[3] = np.nan
        with self.assertRaises(ValueError):
            bend(v)
        self.assertTrue(np.isnan(bend(np.full_like(v,np.nan))).all())

    def test_single_pair(self):
        d = np.zeros((2,9,4))
        d[0,:,0] = 5.
        d[1,:,1] = 3.
        d[:,:,PEAK] = .5
        d[0,0,PEAK] = -.5
        d[1,0,:] = np.nan
        y = extrema(d,abs(d),d,np.arange(2))
        self.assertEqual(y["low_dex"],-.5)
        self.assertEqual(y["joint_dex"],3.)
        self.assertEqual((y["pairs"],y["positive"],y["beam_flips"],y["mass_flips"]),(17,16,1,0))

    def test_common_mass_and_maps(self):
        v = np.ones((48,19,6))*25.
        v[:,1:] *= 1.05
        v[16,2] = v[0,0]
        v[16:18,0] *= 1.2
        w = transform(TRIP)[2]
        rows = list(alternatives(v,bend(v),"nfw",np.array([0,1,16,17]),w))
        self.assertEqual([r["pairs"] for r in rows],[36,72,72,144])
        self.assertGreater(rows[0]["full_pct"],0.)
        self.assertEqual(rows[1]["full_pct"],0.)
        self.assertGreater(rows[2]["full_pct"],0.)
        self.assertAlmostEqual(rows[3]["shape_pct"],0.)
        alt = v.copy()
        alt[1,0] = np.nan
        y = changes(v,bend(v),alt,bend(alt))
        self.assertEqual(y["common"],47*18)
        self.assertAlmostEqual(y["target_dex"],0.)


if __name__=="__main__":
    unittest.main()
