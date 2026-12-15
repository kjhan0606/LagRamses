import unittest

import numpy as np

from eso_pair_sources import balanced, axes, RADII
from eso_pair_forces import evaluate, aggregate
from eso_pair_ml import interval


class TestPair(unittest.TestCase):
    def test_intervals(self):
        gas = np.array([[1.],[2.]])
        light = gas[::-1]
        np.testing.assert_allclose(interval(gas,light,0.),[.5,.5])
        np.testing.assert_allclose(interval(gas,light,np.log10(1.5)),[.2,.8])
        self.assertIsNone(interval(gas,light,0.,.6,1.))
        self.assertIsNone(interval(gas,gas,.03))
        self.assertIsNone(interval(-gas,-light,.05))
        self.assertIsNone(interval(np.stack([gas,gas]),np.stack([light,2*light]),.001))
        # Allow both accelerations to vanish at the pure gas endpoint.
        self.assertEqual(interval(0*gas,light,.03),(0.,0.))

    def test_balance(self):
        flux = np.array([-1.,4.,-2.,7.,-1.])
        values, result = balanced(np.arange(5.),flux,np.arange(6.))
        np.testing.assert_array_equal(values,[0,1,0,6,0])
        self.assertEqual(result["edges_arcsec"],[0.,3.,5.])
        with self.assertRaises(ValueError):
            balanced(np.arange(5.),-flux,np.arange(6.))

    def test_axes(self):
        np.testing.assert_allclose(axes(60.,0.)@np.array([2.,3.]),[3.,4.])

    def test_pairs(self):
        inward = np.ones((13,64))*1e-11
        supported = np.ones((13,11),bool)
        def rows():
            return list(evaluate(RADII,inward,inward*2,inward+2e-11,supported))
        base = rows()
        self.assertEqual(len(base),9)
        self.assertTrue(all(r["pass_003"] for r in base))
        # Changing the last of 11 negative-side samples must alter the first triple.
        inward[0,37] *= 10**.04
        altered = rows()
        self.assertFalse(altered[0]["pass_003"])
        self.assertTrue(altered[0]["pass_005"])
        supported[0,0] = False
        self.assertFalse(rows()[0]["pass_005"])
        supported[0,0] = True
        inward[0,37] = 0.
        self.assertIsNone(rows()[0]["mismatch_dex"])
        joint = aggregate([base,rows()])
        self.assertEqual(joint["passed_005"],8)
        self.assertEqual(joint["positive"],8)


if __name__ == "__main__":
    unittest.main()
