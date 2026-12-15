import unittest
import numpy as np

from ddo154_observed_sphere import observed_sphere, replay, dual_floor


def native(v,d,err):
    rows = np.zeros((len(v),10))
    rows[:,2],rows[:,8] = v,d
    rows[:,3] = rows[:,9] = err
    return rows


class ObservedSphere(unittest.TestCase):
    def test_width_repair_does_not_shift_well_constrained_rotation(self):
        # A tiny line-width coefficient can require a much larger correction
        # than a well resolved rotation constraint.
        eq = np.array([[1.,1.e-10]])
        obs = np.diag([1.,1.e-4])
        out = dual_floor(eq,np.array([2002.]),obs,np.array([2000.,1.]),
                         np.full(2,.1),np.full(2,.1),np.ones(1),np.array([1.,0.]))
        self.assertAlmostEqual(out["width_repair"],1.e-6,places=12)
        self.assertLess(out["rotation_repair_max"],1.e-11)
        self.assertGreater(out["lower"],out["uniform_lower"]+.0019)
        self.assertLessEqual(out["lower"],2.-1.e-6)

    def test_baryons_alone_too_fast(self):
        rows = native([8.],[3.],1.)
        fit = observed_sphere(np.ones((1,1)),np.zeros((1,1)),([100.],[9.]),
                              [1.,2.],np.array([[1.,5.],[1.,3.]]),rows)
        for mode in ("isotropic","variable_ratio"):
            out = fit[mode]
            self.assertEqual(out["status"],"outside")
            self.assertAlmostEqual(out["lower"],36/17,places=7)
            self.assertAlmostEqual(out["upper"],36/17,places=7)
            self.assertEqual(out["ball_radii_kpc"],[])

    def test_incompatible_rotation_and_width(self):
        # At 60 degrees a unit ratio gives w = V². For free in-plane
        # stress the smallest apparent variance is V²/4.
        fit = observed_sphere(np.ones((1,1)),np.zeros((1,1)),([1.],[1.]),
                              [1.],np.ones((2,1)),native([4.],[1.],.1),60.)
        for mode,f in (("isotropic",1.),("variable_ratio",.25)):
            expected = (16*f-1)/(.79*f+.21)
            out = fit[mode]
            self.assertAlmostEqual(out["lower"],expected,places=7)
            self.assertAlmostEqual(out["upper"],expected,places=7)
            np.testing.assert_allclose(np.square(out["projected_dispersion_kms"]),
                                       f*np.square(out["rotation_kms"]))

    def test_positive_mixture_and_window_replay(self):
        from ddo154_column import sphere_basis
        r = np.array([1.,2.,3.])
        z = np.array([.1,.2,.3,.4])
        edges,basis = sphere_basis(r,z,z*np.array([.4,.3,.2,.1]))
        mass = np.vstack((np.eye(3),np.ones(3)/3))
        pressure = np.array([[1.,-1.,0.],[0.,.5,-.5],[0.,0.,1.],[.1,.2,.3]])
        baryons = (np.array([70.,82.,93.]),np.array([3.,2.,1.]))
        a,d = np.split(basis[:,[2,6,11]]@[2.,4.,1.],2)
        u = baryons[1]+d
        v2 = baryons[0]+a-pressure[:3]@u
        pressure[-1] = pressure[:3].mean(axis=0)
        rows = native(np.sqrt(v2),np.sqrt(u),.3)
        for scale in (np.ones(len(edges)),np.geomspace(.01,100,len(edges))):
            fit = observed_sphere(mass,pressure,baryons,edges,basis*scale,rows)
            for mode in ("isotropic","variable_ratio"):
                out = fit[mode]
                self.assertEqual(out["status"],"inside")
                self.assertAlmostEqual(out["upper"],0.,places=7)
                idx = np.searchsorted(edges,out["ball_radii_kpc"])
                delta = (basis*scale)[:,idx]@out["ball_force_per_radius_v2_kpc2"]
                radial,vertical = np.split(np.concatenate(baryons)+delta,2)
                k = np.array(out["radial_over_vertical_variance"])
                self.assertGreaterEqual(k.min(),0.)
                np.testing.assert_allclose(mass@v2+pressure@(k*vertical),mass@radial,atol=1.e-8)
                self.assertLess(np.max(abs(np.array(out["projected_dispersion_kms"])-rows[:,8])),1.e-8)

    def test_shared_halo_is_not_a_fit_per_ring(self):
        # A single nonnegative coefficient cannot fit both radial demands.
        r = native([2.,4.],[1.,1.],.1)
        args = (np.eye(2),np.zeros((2,2)),([1.,1.],[1.,1.]),[1.],np.ones((4,1)),r)
        fit = observed_sphere(*args)
        self.assertGreater(fit["variable_ratio"]["lower"],1.)
        replay(fit,*args)
        fit["variable_ratio"]["native_weights"][0] = -20.
        with self.assertRaises(ArithmeticError):
            replay(fit,*args)
        fit = observed_sphere(*args)
        fit["isotropic"]["rotation_kms"][0] += .1
        with self.assertRaises(AssertionError):
            replay(fit,*args)
        for angle in (0.,90.):
            with self.assertRaises(ValueError):
                observed_sphere(*args,inclination=angle)
        r[0,3] = 0.
        with self.assertRaises(ValueError):
            observed_sphere(*args)
