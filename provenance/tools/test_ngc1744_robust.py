import unittest
import numpy as np

from ngc1744_robust import robust
from ngc1744_separation import separate


class RobustTest(unittest.TestCase):
    def solve(self,q,c,modes,amp):
        q,c = np.array(q,dtype=float),np.array(c,dtype=float)
        cov = np.eye(q.shape[1])
        return robust(q,c,cov,np.array(modes),amp,separate(q,c,cov))

    def test_rotation_saves_signal(self):
        # The original (1,1) direction loses its margin. The second axis survives.
        r = self.solve([[1,1]],[[0,0]],[[1,0],[0,0]],2.)
        self.assertAlmostEqual(r["upper_at_unit_noise"],1.,places=5)
        self.assertAlmostEqual(r["lower_at_unit_noise"],1.,places=5)
        np.testing.assert_allclose(r["weights"],[0.,1.],atol=1e-5)

    def test_two_free_phases(self):
        for amp in (.25,1.,2.):
            r = self.solve([[3,4]],[[0,0]],[[1,0,1,0],[0,1,0,1]],amp)
            for key in ("lower_at_unit_noise","upper_at_unit_noise"):
                self.assertAlmostEqual(r[key],max(0.,5-4*amp),places=5)

    def test_scenario_hull(self):
        r = self.solve([[3,-3],[3,4]],[[1,0],[0,1]],np.eye(2),.5)
        self.assertAlmostEqual(r["lower_at_unit_noise"],1.,places=5)
        self.assertAlmostEqual(r["upper_at_unit_noise"],1.,places=5)
