"""Compare the joint force fit to independent uniform-ball linear programs."""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"provenance/tools"))
from rar_zoom_spherical import fit, joint


class Spherical(unittest.TestCase):
    def test_same_sphere(self):
        # The point (3,4) shares r=5 with the outer midplane ring.
        # A uniform sphere fits the plane. Adding 1.8 units to the
        # vertical force requires at least 1.8/(1+4/5)=1 unit of error.
        out = joint([3.,5.],[4.],[3.,5.],[[3.,6.]],[[5.8,4.8]])
        for key,expected in zip(out,(0.,1.,1.),strict=True):
            self.assertAlmostEqual(out[key]["min_component_error_m_s2"],expected)
        self.assertEqual(out["all_components"]["radii_kpc"],[3.,5.,np.hypot(5.,4.)])

    def test_shell_order_alone(self):
        # A radial vector at each point need not admit a common density profile.
        out = joint([3.],[4.],[3.],[[6.]],[[8.]])
        self.assertGreater(out["with_vertical"]["min_component_error_m_s2"],0.)
        self.assertAlmostEqual(out["all_components"]["min_component_error_m_s2"],12/7)

    def test_independent_program(self):
        rng = np.random.default_rng(376)
        for _ in range(30):
            r = rng.integers(1,10,14).astype(float)
            p = rng.uniform(.01,1.,len(r))
            g = rng.uniform(-1.,6.,len(r))
            out = fit(r,p,g*1.e-11)
            u = np.unique(r)
            matrix = np.minimum.outer(r,u)**3*(p/r**2)[:,None]
            a = np.c_[np.vstack([matrix,-matrix]),-np.ones(2*len(r))]
            opt = linprog(np.r_[np.zeros(len(u)),1.],a,np.r_[g,-g])
            self.assertTrue(opt.success)
            self.assertAlmostEqual(out["min_component_error_m_s2"]*1.e11,opt.fun,places=8)
            mass = u**2*np.array(out["inward_m_s2"])*1.e11
            slopes = np.diff(np.r_[0.,mass])/np.diff(np.r_[0.,u**3])
            self.assertGreaterEqual(slopes.min(),-1.e-10)
            self.assertTrue(np.all(np.diff(slopes)<=1.e-10))

    def test_invalid(self):
        for p in (0.,-1.,2.,np.nan):
            with self.assertRaises(ValueError):
                fit([1.],[p],[1.])
