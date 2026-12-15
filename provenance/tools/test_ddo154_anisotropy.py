import copy
import unittest

import numpy as np

from ddo154_anisotropy import Profile


def make(v=(4.,), d=(4.,), ev=.5, ed=.25, basis=None, pressure=None):
    n = len(v)
    rows = np.zeros((n, 10))
    rows[:, 2], rows[:, 8] = v, d
    rows[:, 3], rows[:, 9] = ev, ed
    if basis is None:
        basis = np.ones((2*n, 1))
    return Profile(np.eye(n), np.zeros((n, n)) if pressure is None else pressure,
                   (np.ones(n), np.ones(n)), np.arange(1, basis.shape[1]+1), basis, rows, 60.)


class Anisotropy(unittest.TestCase):
    def check_pair(self, model, j, lower, upper, seed=(0,)):
        for sign, target in ((1, lower), (-1, -upper)):
            result = model.endpoint(j, sign, seed)
            model.check(j, sign, result)
            self.assertAlmostEqual(result["signed_attained"], target, places=7)
            self.assertAlmostEqual(result["signed_lower"], target, places=7)

    def test_single_ball(self):
        # With zero pressure, Z = x and w = (3u+Z)/4.
        self.check_pair(make(), 0, (4*3.75**2/4.5**2-1)/3, (4*4.25**2/3.5**2-1)/3)

    def test_shared_ball(self):
        # The second ring raises the first ring's minimum Z from 3.5² to 4².
        obj = make(v=(4., 4.5), d=(4., 3.))
        self.check_pair(obj, 0, (4*3.75**2/4.5**2-1)/3, (4*4.25**2/4**2-1)/3)
        self.check_pair(obj, 1, (4*2.75**2/4.5**2-1)/3, (4*3.25**2/4**2-1)/3)

    def test_missing_column_and_rescaling(self):
        # At fixed x, Z ranges from 1+(x-1)/2 to x. The second ball
        # sets the upper ratio even if absent from the initial columns.
        for units in (1.e-3, 1., 1.e3):
            obj = make(basis=np.array([[1., 2.*units], [1., units]]))
            self.check_pair(obj, 0, (4*3.75**2/4.5**2-1)/3, (4*4.25**2/6.625-1)/3)

    def test_pressure(self):
        # x+u=Z and w=u+x/4. Thus u/Z=(4w-x)/(4w+3x).
        low, high = 4*3.75**2, 4*4.25**2
        self.check_pair(make(pressure=np.ones((1, 1))), 0,
                        (low-4.5**2)/(low+3*4.5**2), (high-3.5**2)/(high+3*3.5**2))

    def test_nonnegative_and_infeasible(self):
        self.check_pair(make(d=(2.,)), 0, 0., (4*2.25**2/3.5**2-1)/3)
        with self.assertRaises(ArithmeticError):
            make(d=(1.,)).endpoint(0, 1, (0,))
        with self.assertRaises(ValueError):
            make(ev=0.)

    def test_reject_tampering(self):
        obj = make()
        result = obj.endpoint(0, -1, [0])
        for key in ("radial_variance", "beta", "ball_coefficients"):
            bad = copy.deepcopy(result)
            bad[key][0] -= .1
            with self.assertRaises((ValueError, ArithmeticError)):
                obj.check(0, -1, bad)
        # A certificate derived from the first column alone fails on the full cone.
        other = make(basis=np.array([[1., 2.], [1., 1.]]))
        with self.assertRaises(ArithmeticError):
            other.check(0, -1, result)


if __name__ == "__main__":
    unittest.main()
