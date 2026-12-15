import unittest
import numpy as np
from mhongoose_npool import bend, envelopes, RADII


class Companion(unittest.TestCase):
    def test_speed(self):
        v = RADII**.63
        np.testing.assert_allclose(bend(v),0.,atol=1.e-12)
        v[2] *= 10**.03
        self.assertAlmostEqual(bend(v)[0],.06)
        self.assertLess(bend(v)[2],0)

    def test_independence(self):
        q = np.array([1.,2.])
        h = np.array([.8,1.9])
        self.assertEqual(envelopes(q,h)["direction"],"above")
        self.assertLess(envelopes(q,h)["gap"],0.)
        h = np.array([.4, .8])
        self.assertAlmostEqual(envelopes(q,h)["gap"],.2)
        q[0] = np.nan
        self.assertIsNone(envelopes(q,h)["gap"])


if __name__=="__main__":
    unittest.main()
