"""Compare the joint force fit to independent uniform-ball linear programs."""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"provenance/tools"))
from rar_zoom_spherical import fit, joint, shape_interval, shape_floor


class Spherical(unittest.TestCase):
    def test_same_sphere(self):
        # The point (3,4) shares r=5 with the outer midplane ring.
        # A uniform sphere fits the plane. Adding 1.8 units to the
        # vertical force requires at least 1.8/(1+4/5)=1 unit of error.
        out = joint([3.,5.],[4.],[3.,5.],[[3.,6.]],[[5.8,4.8]])
        for key,expected in zip(("midplane","with_vertical","all_components"),(0.,1.,1.),strict=True):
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

    def test_shape_positivity(self):
        r = np.array([1.,2.,4.])
        for power in (0.,1.,1.5,2.,2.5):
            g = r**(-power)
            info = shape_interval(r,g,g)
            if power>2:
                self.assertEqual(info["status"],"no_constant_shape")
                continue
            self.assertAlmostEqual(info["q_min"],np.sqrt(power/2))
            if power>1:
                self.assertAlmostEqual(info["q_max"],1/np.sqrt(power-1))
        self.assertEqual(shape_interval(r,[1,0,0],[1,0,0])["status"],"vanishing_outer_force")

    def test_flat_direction_conflicts_with_flat_rotation_curve(self):
        # A flat rotation curve requires q>=1/sqrt(2). The local
        # off-plane ratio alone permits q=1/2.
        args = ([1.,2.],[1.,.5],[1.],[1.],[1.])
        valid = shape_floor(*args,[2.])
        self.assertLess(valid["feasible_relaxation_m_s2"],1.e-12)
        bad = shape_floor(*args,[4.])
        self.assertGreater(bad["component_error_floor_m_s2"],.05)
        self.assertAlmostEqual(bad["q_min"],bad["q_max"])
        zero = shape_floor([1.],[0.],[1.],[1.],[0.],[0.])
        self.assertIsNone(zero["q_max"])

    def test_amplitude_tie(self):
        out = shape_floor([5.],[5.],[3.],[4.],[6.],[8.])
        self.assertLess(out["feasible_relaxation_m_s2"],1.e-13)
        sphere = next(v for v in out["fixed_shapes"] if v["q"]==1)
        self.assertEqual(sphere["m_kpc"],[5.])
        self.assertAlmostEqual(sphere["min_component_error_m_s2"],20/9)
        self.assertAlmostEqual(sphere["equatorial_inward_m_s2"][0],65/9)
        with self.assertRaises(ValueError):
            shape_floor([5.],[5.],[3.],[3.],[6.],[8.],matched=True)

    def test_fixed_shapes_linear_program(self):
        rng = np.random.default_rng(274)
        r = np.arange(1.,6.)
        R,z = r*.6,r*.8
        for _ in range(10):
            g,x,y = rng.uniform(-1,5,(3,len(r)))
            out = shape_floor(r,g,R,z,x,y,matched=True)
            for row in out["fixed_shapes"]:
                q = row["q"]
                beta = min(2+q**-2,1+2*q*q)
                off = r if q==1 else np.hypot(R,z/q)
                m = np.r_[r,off,off]
                nodes = np.unique(m)
                np.testing.assert_allclose(row["m_kpc"],nodes)
                # Independent nonnegative increments at each knot.
                a = (np.r_[r,R,z/q**2]/m**beta)[:,None]*(m[:,None]>=nodes)
                target = np.r_[g,x,y]
                opt = linprog(np.r_[np.zeros(len(nodes)),1.],
                              np.c_[np.vstack([a,-a]),-np.ones(2*len(m))],
                              np.r_[target,-target])
                self.assertTrue(opt.success)
                self.assertAlmostEqual(row["min_component_error_m_s2"],opt.fun,places=8)
                u = nodes**(beta-1)*row["equatorial_inward_m_s2"]
                self.assertGreaterEqual(np.diff(np.r_[0.,u]).min(),-1.e-10)

    def test_grid_extrema(self):
        from rar_zoom_spherical import matched_ranges
        out = matched_ranges([5.],[4.],[[4.],[5.]],[[[6.]],[[7.]]],[[[9.]],[[8.]]])
        sphere = next(v for v in out['fixed_shapes'] if v['q']==1)
        self.assertAlmostEqual(sphere['min_extra_error_m_s2'],20/9)
        self.assertEqual(sphere['lower_limit']['component'],'vertical')
        self.assertEqual(sphere['lower_limit']['grid_index'],1)
        self.assertEqual(sphere['upper_limit']['component'],'midplane')
        self.assertEqual(sphere['upper_limit']['grid_index'],1)
        conflict = matched_ranges([5.,10.],[4.],[[1.,1.]],[[[1.,10.]]],[[[10.,1.]]])
        self.assertGreater(conflict['component_error_floor_m_s2'],1.)
        negative = matched_ranges([5.],[4.],[[-2.]],[[[0.]]],[[[0.]]])
        for item in negative['fixed_shapes']:
            self.assertEqual(item['min_extra_error_m_s2'],2.)
            self.assertIsNone(item['lower_limit'])

    def test_interval_program(self):
        from rar_zoom_spherical import matched_ranges
        rng = np.random.default_rng(772)
        r,h = np.arange(2.,7.),np.array([.5,1.])
        z = np.broadcast_to(h[:,None],(2,5))
        R = r*np.sqrt(1-(z/r)**2)
        for _ in range(12):
            g = rng.uniform(-1.,6.,(3,25))
            out = matched_ranges(r,h,g[:,:5],g[:,5:15].reshape(3,2,5),g[:,15:].reshape(3,2,5))
            for row in out['fixed_shapes']:
                q = row['q']
                off = np.broadcast_to(r,R.shape) if q==1 else np.hypot(R,z/q)
                m = np.r_[r,off.ravel(),off.ravel()]
                beta = min(2+1/q**2,1+2*q*q)
                c = np.r_[r,R.ravel(),z.ravel()/q**2]/m**beta
                matrix = c[:,None]*(m[:,None]>=np.unique(m))
                opt = linprog(np.r_[np.zeros(matrix.shape[1]),1.],
                              np.c_[np.vstack([matrix,-matrix]),-np.ones(50)],
                              np.r_[g.max(0),-g.min(0)])
                self.assertTrue(opt.success)
                self.assertAlmostEqual(opt.fun,row['min_extra_error_m_s2'],places=8)

    def test_variable_shape_margin(self):
        from rar_zoom_spherical import nesting_ranges
        # Kuzmin directions, each scaled to (R,z+1). At the first
        # equatorial contact 3/(1-e) = 4 + (1.25-e)/(4+2e).
        r,z = np.array([[1.,2.]]),np.array([[1.,.25]])
        e = (np.sqrt(65**2+4*28*21)-65)/56
        self.assertGreater(3/(2+e),.0625+.5*(2+e)/(1.25-e))
        for width in (0.,.12,.30):
            er = np.array([r-width,r+width])
            ez = np.array([z+1-width,z+1+width])
            out = nesting_ranges(r,z,er*1.e-11,ez*1.e-11,margin=True)
            self.assertAlmostEqual(out['extra_error_floor_m_s2']*1.e11,max(0.,e-width),places=10)
            self.assertAlmostEqual(out['first_unresolved_m_s2']*1.e11,max(0.,e-width),places=10)
            self.assertEqual(out['limiting_crossing_pair'] is not None,width<e)
