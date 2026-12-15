import unittest
import numpy as np
from mhongoose_nfield import CASES, RADII, log_bend
from eso_pair_ml import limits


class Fields(unittest.TestCase):
    def test_log(self):
        g = np.repeat((1.e-10/RADII**2)[:,None],64,axis=1)
        np.testing.assert_allclose(log_bend(g), 0., atol=1.e-13)
        g[5,:] *= 10**.07
        self.assertAlmostEqual(log_bend(g)[3], .07)
        g[5,0] *= -1
        np.testing.assert_array_equal(np.flatnonzero(np.isnan(log_bend(g))), [1,3,5])

    def test_common(self):
        gas = np.ones((2,2,13,2,11))
        stars = np.ones_like(gas)
        ok = np.ones((2,13,11), bool)
        gas[0,:,:,1,:] += 1.
        stars[0,:,:,0,:] += 1.
        gas[1,:,:,1,:] += 2.
        stars[1,:,:,0,:] += 1.
        for c in (0,1):
            assert all(v["allowed_003"] for v in limits(gas[c:c+1],stars[c:c+1],ok[c:c+1]))
        self.assertTrue(all(not v["allowed_005"] for v in limits(gas,stars,ok)))
        self.assertEqual(len(set(CASES)),6)


if __name__=="__main__":
    unittest.main()
