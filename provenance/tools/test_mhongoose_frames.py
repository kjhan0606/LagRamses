import unittest

import numpy as np

from mhongoose_frames import NORMAL,allowed,threshold,check,cartesian


class Frames(unittest.TestCase):
    def test_per_angle_relaxation(self):
        q = np.ones((1,3,2,11))
        q[:,:,0] += .3*(-1.)**np.arange(11)
        q[:,:,1] -= .3*(-1.)**np.arange(11)
        rec = check(q,q,0.,1.)
        self.assertTrue(rec["arbitrary_003"])
        self.assertEqual(rec["uniform_005"],"infeasible")

    def test_uniform_vector_per_map(self):
        q = np.ones((2,3,2,11))
        dot = np.array([[.8,-.3],[-.3,.4]])@NORMAL.T
        q[:,:,0] += dot[:,None,:]
        q[:,:,1] -= dot[:,None,:]
        self.assertEqual(cartesian(q,q,threshold(.03),.4,.6),"feasible")
        self.assertEqual(cartesian(q,q,threshold(.03),.4,.6,common=True),"infeasible")

    def test_avoid_pure_endpoint(self):
        g = np.ones((2,3,2,11))
        g[:,:,0] += .3
        g[:,:,1] -= .3
        rec = check(g,2*g,0.,1.)
        self.assertEqual(rec["common_005"],"feasible")
        self.assertGreater(rec["ml_005"],0)
        self.assertLessEqual(rec["actual_dex_005"],.05+1.e-8)

    def test_radius_dependence(self):
        q = np.ones((1,3,2,11))
        q[0,0,0] += .2
        q[0,0,1] -= .2
        q[0,2] = q[0,0,::-1]
        result = check(q,q,0.,1.)
        self.assertAlmostEqual(result["lower_bound_dex"],np.log10(1.2/.8),places=9)
        self.assertEqual(result["uniform_005"],"excluded_by_relaxation")
        mirror = q[:,:,::-1]
        np.testing.assert_allclose(allowed(q,mirror,0.,0.,1.),[.5,.5],atol=1e-9)
        self.assertIsNone(allowed(q,mirror,0.,.6,1.))
        self.assertEqual(cartesian(q,mirror,0.,0.,1.),"feasible")
        self.assertIsNone(allowed(-q,-q,1.,0.,1.))


if __name__=="__main__":
    unittest.main()
