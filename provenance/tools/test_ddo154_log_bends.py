import itertools
import unittest

import numpy as np
from ddo154_log_bends import log_bounds


class LogBends(unittest.TestCase):
    def setUp(self):
        self.rows = np.zeros((3,12))
        self.rows[:,2] = [25.,28.,30.]
        self.rows[:,3] = [1.,1.2,.9]
        self.rows[:,8] = [6.,7.,8.]
        self.rows[:,9] = [.7,.6,.8]
        self.m = np.array([[.8,.2,0],[.2,.6,.2],[0,.1,.9]])
        self.p = np.array([[-4.,3.,0.],[1.,-3.,2.],[0.,5.,-4.]])
        self.w = np.array([[1.,-2.,1.],[1.,0.,-1.]])
        self.q = self.m@self.rows[:,2]**2
        self.n = self.q+[12.,-10.,8.]

    def run_case(self):
        return log_bounds(self.q,self.n,self.m,self.p,self.w,self.rows)

    def score(self,rotation,dispersion):
        shift = self.p@(np.square(dispersion)-self.rows[:,8]**2)
        obs = self.m@np.square(rotation)
        def loss(x):
            return np.sum((self.w@(np.log10(x-shift)-np.log10(obs)))**2)
        return loss(self.n)-loss(self.q)

    def test_corners_and_interior(self):
        result = self.run_case()
        self.assertEqual(result["status"],"reversal")
        lo,hi = result["outer_dex2"]
        for point in itertools.product((-1.,0.,1.),repeat=6):
            v = self.rows[:,2]+self.rows[:,3]*point[:3]
            d = self.rows[:,8]+self.rows[:,9]*point[3:]
            self.assertTrue(lo<=self.score(v,d)<=hi)
        for trial in result["trials"]:
            for key,i in (("rotation_kms",2),("dispersion_kms",8)):
                self.assertTrue(np.all(abs(trial[key]-self.rows[:,i])<=self.rows[:,i+1]+1e-12))
            self.assertAlmostEqual(trial["loss_dex2"],self.score(trial["rotation_kms"],trial["dispersion_kms"]))

    def test_swap_and_scale(self):
        self.rows[:,[3,9]] *= .001
        a = self.run_case()
        self.assertEqual(a["status"],"qumond")
        self.q,self.n = self.n*9,self.q*9
        self.rows[:,[2,3,8,9]] *= 3
        b = self.run_case()
        self.assertEqual(b["status"],"nfw")
        np.testing.assert_allclose(a["outer_dex2"],-np.array(b["outer_dex2"])[::-1],atol=1e-13)

    def test_tie_and_invalid(self):
        self.n = self.q.copy()
        self.assertEqual(self.run_case()["status"],"undetermined")
        self.p *= 100
        self.assertEqual(self.run_case()["status"],"nonpositive_in_box")
        self.rows[0,3] = -1
        with self.assertRaises(ValueError):
            self.run_case()
