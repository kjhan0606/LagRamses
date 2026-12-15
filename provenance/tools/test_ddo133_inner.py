import unittest
import numpy as np
from ddo133_inner import solve, bend, PEAK, I, J


class InnerPerturbation(unittest.TestCase):
    def test_inverse_and_domain(self):
        x = np.full((3,6),30.)
        l = np.zeros_like(x)
        l[:,I] = .3
        shift = np.array([-3.,1.5,12.])
        y = x+l*shift[:,None]
        result = solve(x,l,bend(y)[:,PEAK])
        np.testing.assert_allclose(result[:2],shift[:2],atol=1.e-11)
        self.assertTrue(np.isnan(result[2]))

    def test_other_rings_and_sign(self):
        x = np.full((1,6),30.)
        l = np.zeros_like(x)
        l[:,I] = .3
        l[:,J] = .003
        y = x-5.*l
        y[:,2] *= 1.1
        delta = solve(x,l,bend(y)[:,PEAK])
        np.testing.assert_allclose(delta,-5.,atol=1.e-11)
        self.assertGreater(np.max(abs(bend(x+delta[:,None]*l)-bend(y))),.05)
        with self.assertRaises(ValueError):
            solve(x,-l,bend(y)[:,PEAK])


if __name__=="__main__":
    unittest.main()
