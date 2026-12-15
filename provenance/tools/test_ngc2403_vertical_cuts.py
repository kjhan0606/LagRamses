import unittest
import numpy as np
from ngc2403_vertical_cuts import compare


class Cuts(unittest.TestCase):
    def test_disc_tradeoff(self):
        s,h = np.array([2.,4.,8.]),np.array([.5,1.])
        low = np.zeros((3,3))
        high = low.copy()
        high[1:] = 1.e-11
        q = .5*high+np.vstack((np.ones_like(s),h[:,None]/s))*1.e-11
        r = compare(s,h,q,low,high,.5)
        self.assertLess(r["mid"],1e-20)
        self.assertGreater(r["matched"],1e-12)
        self.assertLess(r["free"],1e-20)
        self.assertAlmostEqual(r["stellar_ml"],.6)
