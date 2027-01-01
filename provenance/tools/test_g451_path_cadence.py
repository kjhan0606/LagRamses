import unittest
import numpy as np

import test_g451_pathlines
from g451_pathlines import backtrace
from g451_path_cadence import compare, measure, path, substitute


class Cadence(unittest.TestCase):
    def setUp(self):
        self.p = test_g451_pathlines.Paths()
        self.p.setUp()
        self.k = np.array([4096+256*3+16*7])
        self.x = np.array([[16.,7.,3.]])
        self.times = np.exp([0.,.25,1.])

    def sample(self, grids):
        return compare(grids,self.p.lookup,self.p.xyz,self.k,self.times)[0]

    def test_linear_in_log_a(self):
        p = self.p
        grids = [p.mesh(30+p.x-t*t,2*t) for t in [0.,.25,1.]]
        np.testing.assert_allclose(self.sample(grids),0,atol=1.e-13)
        with self.assertRaises(ValueError):
            substitute(grids,self.times[::-1])

    def test_missing_velocity_pulse(self):
        p = self.p
        grids = [p.mesh(30+p.x,0),p.mesh(50,2),p.mesh(29+p.x,0)]
        full,c,thin,d,dx = self.sample(grids)
        np.testing.assert_allclose([full,c,thin,d,dx],[0.,0.,np.log(45/46),0.,1.],atol=1.e-13)
        # The middle density never enters the integral or endpoint density ratio.
        grids[1][:,4] = 30.
        np.testing.assert_allclose(self.sample(grids),[full,c,thin,d,dx],atol=1.e-13)

    def test_equal_spacing_matches_two_step_method(self):
        p = self.p
        grids = [p.mesh(30+p.x,-(p.x-15)*v) for v in (.2,.9,.4)]
        times = np.exp([0.,.5,1.])
        mid = substitute(grids,times)
        end = grids[-1][self.k]
        x,delta,c = path([grids[0],mid,grids[2]],p.lookup,self.x,end,times)
        direct = backtrace([grids[0],grids[-1]],p.lookup,self.x,end,1.,2)
        np.testing.assert_allclose([delta[0],c[0],np.linalg.norm(x-self.x)],direct[0],atol=1.e-13)

    def test_missing_compression_pulse(self):
        p = self.p
        grids = [p.mesh(1.,0.),p.mesh(1.,-2.*(p.x-16)),p.mesh(np.e,0.)]
        full,c,thin,d,dx = self.sample(grids)
        np.testing.assert_allclose([full,c,thin,d,dx],[1.,1.,1.,0.,0.],atol=1.e-13)

    def test_shared_mask_and_signs(self):
        values = np.array([[.3,.3,.2,.4,.1],[-.2,-.1,.1,.1,.2],[.2,-.2,.1,.3,.1]])
        r = measure(values,np.array([-.1,.3,-.2]),.5)
        self.assertEqual(r["opposite_fixed_both_cadences"],2)
        self.assertEqual(r["opposite_fixed_both_cadences_and_integrals"],1)
        self.assertEqual(r["reversed_material_sign"],1)
        values[0,0] = np.nan
        with self.assertRaises(ValueError):
            measure(values,np.array([-.1,.3,-.2]),.5)
