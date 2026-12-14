import unittest
import numpy as np

from ngc1744_halo_bound import bound, forecast, ordering_cost, M_PER_KPC, PROJECTION, RADII


class HaloBound(unittest.TestCase):
    def check(self,u,g,r,p,expected,**kw):
        out = bound(u,g,r,p,**kw)
        self.assertLessEqual(out["lower_kms"],expected+1.e-10)
        self.assertGreaterEqual(out["upper_kms"],expected-1.e-10)
        m = np.asarray(out["feasible_GM_kpc_kms2"])
        self.assertTrue(m[0]>=0 and np.all(np.diff(m)>=0))
        v2 = g*r[:,None]*M_PER_KPC/1.e6 + m[:,None]/r[:,None]
        self.assertTrue((v2>=-1.e-10).all())
        model = out["feasible_vsys_kms"] + np.array([1.,-1.])[:,None,None]*p*np.sqrt(v2.clip(min=0))
        self.assertAlmostEqual(abs(model-u).max(),out["upper_kms"],places=8)
        return out

    def test_spherical_mass_and_global_shift(self):
        rng = np.random.default_rng(1744)
        g = rng.uniform(-.05,1.,(2,len(RADII),len(PROJECTION)))*1.e-10
        r = RADII[:,None]
        m = 3000*r**1.3
        v = np.sqrt(g*r*M_PER_KPC/1.e6+m/r)*PROJECTION
        v[1] *= -1
        for s in (0.,900.,-200.):
            out = self.check(v+s,g,RADII,PROJECTION,0.)
            self.assertEqual(out["status"],"bounded")
            self.assertLessEqual(out["upper_kms"],.001)
            self.assertAlmostEqual(out["feasible_vsys_kms"],s,delta=.001)

    def test_negative_shell_mass(self):
        # At radii 1 and 4 the speeds must satisfy v1 <= 2 v2.
        # At the minimax solution 100-e = 2*(20+e).
        u = np.array([[[100.],[20.]],[[-100.],[-20.]]])
        out = self.check(u,np.zeros_like(u),np.array([1.,4.]),[1.],20.)
        self.assertEqual(out["status"],"bounded")
        # A budget-limited search must not advertise a tight interval.
        asymmetric = np.array([[[100.]],[[-50.]]])
        g = asymmetric**2*1.e6/M_PER_KPC
        out = self.check(asymmetric,g,np.array([1.]),[1.],0.,limit=1)
        self.assertEqual(out["status"],"loose_bounds")
        self.assertEqual(self.check(asymmetric,g,np.array([1.]),[1.],0.)["status"],"bounded")

    def test_common_velocity_and_signed_projection(self):
        # Each ring separately has an exact fit with a different systemic velocity.
        u = np.array([[[75.],[85.]],[[-85.],[-75.]]])
        g = np.zeros_like(u)
        for values,expected in ((u,5.),(-u,85.)):
            out = self.check(values,g,np.array([1.,2.]),[1.],expected)
            self.assertEqual(out["status"],"bounded")
        # A negative fitted halo mass would be needed to offset the baryons.
        self.check(u*0.,g+100.*1.e6/(M_PER_KPC*np.array([[1.],[2.]])),np.array([1.,2.]),[1.],10.)

    def test_ordering_only(self):
        u = np.array([[[100.],[20.]],[[-100.],[-20.]]])
        for offset in (0.,900.):
            result = ordering_cost(u+offset,np.zeros_like(u),[1.,4.],[1.])
            free = result["independent_ring_masses"]
            self.assertLessEqual(free["upper_kms"],.001)
            self.assertGreater(free["feasible_GM_kpc_kms2"][0],free["feasible_GM_kpc_kms2"][1])
            cost = result["ordering_cost_kms"]
            self.assertTrue(cost["resolved_positive"])
            self.assertLessEqual(cost["lower"],20.)
            self.assertGreaterEqual(cost["upper"],20.)
            self.assertLessEqual(cost["upper"]-cost["lower"],.002)

    def test_no_ordering_penalty_for_angular_or_velocity_mismatch(self):
        # A common zero point cannot remove the angular scatter in the
        # first example or the opposite ring offsets in the second.
        angular = np.array([[[70.,90.],[70.,90.]],[[-70.,-90.],[-70.,-90.]]])
        offsets = np.array([[[75.],[85.]],[[-85.],[-75.]]])
        for u,e in ((angular,10.),(offsets,5.)):
            result = ordering_cost(u,np.zeros_like(u),[1.,2.],np.ones(u.shape[-1]))
            self.assertAlmostEqual(result["upper_kms"],e,delta=.001)
            self.assertAlmostEqual(result["independent_ring_masses"]["upper_kms"],e,delta=.001)
            self.assertFalse(result["ordering_cost_kms"]["resolved_positive"])
            self.assertLessEqual(result["ordering_cost_kms"]["upper"],.002)

    def test_unresolved_when_bounds_overlap(self):
        u = np.array([[[100.],[20.]],[[-100.],[-20.]]])
        u[1] *= .3
        result = ordering_cost(u,np.zeros_like(u),[1.,4.],[1.],limit=1)
        self.assertEqual(result["status"],"loose_bounds")
        self.assertFalse(result["ordering_cost_kms"]["resolved_positive"])

    def test_flux_mask(self):
        ok = np.zeros(len(RADII),bool)
        u = np.zeros((2,len(RADII),len(PROJECTION)))
        g = u.copy()
        u[0,0,0] = np.nan
        def status():
            return forecast(ok,g,[("test","beam",u)])["cases"][0]["status"]
        self.assertEqual(status(),"no_complete_ring")
        ok[1] = True
        self.assertEqual(status(),"bounded")
        ok[0] = True
        self.assertEqual(status(),"unsupported")
