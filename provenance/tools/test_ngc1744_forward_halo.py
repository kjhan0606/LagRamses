import unittest

import numpy as np
from scipy.sparse import csr_matrix, eye

from ngc1744_forward_halo import bracket, KPC_PER_ARCSEC, M_PER_KPC
from ngc1744_halo_bound import ordering_cost


class ForwardHalo(unittest.TestCase):
    def setUp(self):
        self.s = np.sin(np.deg2rad(62))
        self.xy = np.array([[1.,0.],[4.,0.],[-1.,0.],[-4.,0.]])/KPC_PER_ARCSEC
        self.w = csr_matrix(np.kron(np.eye(2),[[.9,.1],[.1,.9]]))

    def test_beam_can_mimic_negative_shell(self):
        # The two weighted averages at nominal 2 and 3 kpc have a constant
        # underlying GM of 10000. The sampled light is at 1 and 4 kpc.
        source = self.s*np.array([100.,50.,-100.,-50.])
        data = self.w@source+910.
        u = data.reshape(2,2,1)
        apparent = ordering_cost(u,np.zeros_like(u),[2.,3.],[self.s])
        self.assertGreater(apparent["ordering_cost_kms"]["lower"],10.)
        fit = bracket(self.w,self.xy,np.zeros(4),source,data)
        self.assertLess(fit["upper_kms"],1.e-10)
        self.assertLess(fit["lower_kms"],1.e-10)
        self.assertAlmostEqual(fit["feasible_vsys_kms"],910.)

    def test_analytic_nonzero_mismatch(self):
        source = self.s*np.array([100.,20.,-100.,-20.])
        # Ordered halo speeds satisfy v1 <= 2 v4. After mixing the
        # maximal positive ratio is 1.9/1.1. Mixed speeds are 92 and 28.
        expected = self.s*(1.1*92.-1.9*28.)/3.
        fit = bracket(self.w,self.xy,np.zeros(4),source,self.w@source-530.)
        self.assertAlmostEqual(fit["lower_kms"],expected,places=7)
        self.assertGreaterEqual(fit["upper_kms"],expected-1.e-10)
        # Even a different feasible seed cannot change the lower bound.
        other = bracket(self.w,self.xy,np.zeros(4),source*2,self.w@source)
        self.assertAlmostEqual(other["lower_kms"],expected,places=7)

    def test_signed_baryons_and_cross_axis_mixing(self):
        rng = np.random.default_rng(1744)
        r = np.arange(1.,31.)
        angles = rng.uniform(-np.pi,np.pi,len(r))
        xy = r[:,None]*np.column_stack([np.cos(angles),np.sin(angles)])/KPC_PER_ARCSEC
        b = rng.uniform(-.9,2.,len(r))*r*1000
        g = b*1.e6/(r**2*M_PER_KPC)
        source = self.s*np.cos(angles)*np.sqrt((r*1000+b)/r)
        w = rng.uniform(size=(15,len(r)))
        w = csr_matrix(w/w.sum(axis=1)[:,None])
        for bins in (1,5,128):
            fit = bracket(w,xy,g,source,w@source+300.,bins=bins)
            self.assertLess(fit["lower_kms"],1.e-8)
            self.assertLess(fit["upper_kms"],1.e-8)
        g[0] = np.nan
        self.assertEqual(bracket(w,xy,g,source,w@source)["status"],"unsupported")
        with self.assertRaises(ValueError):
            bracket(2*w,xy,g,source,w@source)

    def test_masked_tracer(self):
        source = self.s*np.array([100.,50.,-100.,np.nan])
        fit = bracket(eye(4,format="csr")[:3],self.xy,np.zeros(4),source,source[:3])
        self.assertLess(fit["upper_kms"],1.e-10)
