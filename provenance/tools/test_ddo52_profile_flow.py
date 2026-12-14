import unittest
import numpy as np
from scipy.sparse import csr_matrix
from ddo52_profile_flow import channel_model, flow_basis, refit


class Profiles(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(16)
        self.v = np.arange(-26.,27.,2.)
        self.centre = np.linspace(-3,3,24)
        self.los = rng.normal(size=240)*4
        self.basis = rng.normal(size=(240,12))
        self.w = csr_matrix(np.kron(np.eye(24),np.ones((1,10))/10))
        self.spatial = .0001*(np.eye(24)+.1)
        self.spectral = .2**abs(np.subtract.outer(np.arange(27),np.arange(27)))

    def model(self,los,align):
        return channel_model(self.w,np.ones(240),los,self.basis,self.v,np.full(27,2.),
                             self.centre,16.,self.spatial,self.spectral,align)

    def test_actual_covariance_and_derivative(self):
        x = np.linspace(-.4,.4,12)
        for align in (True,False):
            model,chol,a,c = self.model(self.los,align)
            ix = a*27+c
            np.testing.assert_allclose(chol@chol.T,np.kron(self.spatial,self.spectral)[np.ix_(ix,ix)],atol=1e-16)
            direction = np.arange(12)/11.
            _,jac = model(x)
            delta = (model(x+1e-5*direction)[0]-model(x-1e-5*direction)[0])/2e-5
            np.testing.assert_allclose(jac@direction,delta,atol=1e-10)
            fit = refit(model,chol,model(x)[0])
            self.assertTrue(fit["converged"])
            self.assertLess(fit["residual_norm"],1e-7)
            np.testing.assert_allclose(fit["flux_parameters_kms"],x,atol=1e-6)

    def test_alignment_removes_translation_but_preserves_width(self):
        shifted = self.los+np.repeat(self.centre,10)
        def render(los,align):
            return self.model(los,align)[0](np.zeros(12))[0]
        np.testing.assert_allclose(render(shifted,True),render(self.los,True),atol=1e-14)
        self.assertGreater(np.linalg.norm(render(shifted,False)-render(self.los,False)),.01)
        self.assertGreater(np.linalg.norm(render(self.los*2,True)-render(self.los,True)),.01)

    def test_radial_and_tangential_flux_at_knots(self):
        r = np.repeat([36.,72.,108.],8)
        phi = np.tile(np.arange(8)*np.pi/4,3)
        basis = flow_basis(r,phi,np.pi/2)
        np.testing.assert_allclose(basis[:,:3].sum(axis=1),np.sin(phi)*np.cos(3*phi),atol=1e-12)
        np.testing.assert_allclose(basis[:,3:6].sum(axis=1),-np.cos(phi)*np.sin(3*phi),atol=1e-12)
        np.testing.assert_allclose(basis[:,6:9].sum(axis=1),-np.sin(phi)*np.sin(3*phi),atol=1e-12)

    def test_bidirectional_injection(self):
        import json
        from unittest.mock import patch
        from ddo52_profile_flow import experiment
        from ddo52_field_pair import RINGS, M_PER_KPC, SYSTEMIC_KMS
        r = RINGS/20
        base = np.full((52,64),1600.)/(r[:,None]*M_PER_KPC/1e6)
        fields = dict(qumond=base,nfw_plus_baryons=base*1.1)
        phi = np.repeat(np.tile(np.arange(8)*np.pi/4,3),10)
        radius = np.repeat(np.repeat([36.,72.,108.],8),10)
        pixels = self.w,np.ones(240),radius,phi,.8
        with patch("ddo52_profile_flow.load_fields",return_value=(r,fields)), \
             patch("ddo52_profile_flow.emitting_pixels",return_value=pixels):
            v = SYSTEMIC_KMS+np.arange(-60.,61.,2.)
            result = experiment(None,None,None,v,np.full(len(v),2.),
                SYSTEMIC_KMS+28*np.cos(phi[::10]),self.spatial,np.eye(len(v)),42)
        json.dumps(result,allow_nan=False)
        self.assertEqual(len(result["rows"]),16)
        joint = result["joint_profiles"]
        self.assertEqual({(x["align"],x["halfwidth_kms"]) for x in joint},
                         {(a,w) for a in (True,False) for w in (16.,24.)})
        for row in joint:
            self.assertEqual(len(row["bounds"]),4)
            if row["align"]:
                self.assertLess(row["zero_flow_norm"],1e-9)
        for row in result["rows"]:
            if not row["noisy"]:
                self.assertLess(row["fits"][row["injected"]]["residual_norm"],1e-9)
                for fit in row["fits"].values():
                    if row["align"]:
                        self.assertLess(fit["initial_norm"],1e-9)

    def test_gaussian_minimax(self):
        from scipy.stats import norm
        from ddo52_profile_flow import gaussian_risk
        self.assertEqual(gaussian_risk(0.,0.),dict(minimum=.5,maximum=.5))
        bounds = gaussian_risk(1.,4.)
        self.assertAlmostEqual(bounds["minimum"],norm.cdf(-2.))
        self.assertAlmostEqual(bounds["maximum"],norm.cdf(-.5))
        self.assertAlmostEqual(gaussian_risk(2*norm.isf(.05),4.)["maximum"],.05)
        for bad in ((-1.,1.),(3.,2.),(1.,np.nan)):
            with self.assertRaises(ValueError):
                gaussian_risk(*bad)

    def test_two_independent_flow_caps(self):
        from ddo52_profile_flow import joint_profiles
        # Two orthogonal channels. Only the first can be absorbed by streaming.
        jac = np.zeros((2,12))
        jac[0,0] = 1/np.sqrt(6.)
        def model(offset):
            def linear(x):
                return jac@x+offset,jac
            linear.curvature = lambda weights: 0.
            return linear
        models = dict(qumond=model([2.,.6]),nfw_plus_baryons=model([0.,0.]))
        report = joint_profiles(models,np.diag([2.,3.]),np.eye(12))
        self.assertAlmostEqual(report["zero_flow_norm"],np.hypot(1.,.2))
        for row in report["bounds"]:
            cap = row["per_disc_cap_kms"]
            self.assertAlmostEqual(row["feasible_norm"],np.hypot(max(0.,1.-cap),.2),places=7)
            self.assertAlmostEqual(row["lower_norm"],row["feasible_norm"],places=6)
            self.assertAlmostEqual(row["differential_knot_rms_kms"],min(2.,2*cap),places=6)
            for flow in row["flows"].values():
                self.assertLessEqual(flow["knot_rms_kms"],cap+1.e-12)
        with self.assertRaises(ValueError):
            joint_profiles(models,np.eye(2),np.eye(12),limits=[0.])

    def test_feasible_profile_replay(self):
        from ddo52_profile_flow import joint_profiles
        models = {}
        for name,sign in (("qumond",1.),("nfw_plus_baryons",-1.)):
            models[name],chol,_,_ = self.model(self.los+sign*self.basis[:,0],False)
        report = joint_profiles(models,chol,self.basis)
        last = report["zero_flow_norm"]
        for row in report["bounds"]:
            q,h = [models[name](np.array(flow["flux_parameters_kms"]))[0]
                   for name,flow in row["flows"].items()]
            self.assertAlmostEqual(np.linalg.norm(np.linalg.solve(chol,q-h)),row["feasible_norm"])
            self.assertLessEqual(row["lower_norm"],row["feasible_norm"])
            self.assertLessEqual(row["feasible_norm"],last)
            last = row["feasible_norm"]
        self.assertLess(last,1.e-4)

    def test_gaussian_floor_against_exact_extrema(self):
        from ddo52_profile_flow import joint_profiles
        # A single channel at zero. The nearer Gaussian can move at most
        # cap from the channel centre, and the farther one starts 6 km/s away.
        basis = np.zeros((1,12))
        basis[0,0] = 1/np.sqrt(6.)
        models = {}
        for name, centre in (("qumond",0.),("nfw_plus_baryons",6.)):
            models[name],chol,_,_ = channel_model(csr_matrix([[1.]]),np.ones(1),
                np.array([centre]),basis,np.zeros(1),np.ones(1),np.zeros(1),
                1.,np.array([[1.e-6]]),np.eye(1),False)
        report = joint_profiles(models,chol,basis,limits=(.25,1.,2.,3.,4.))
        sigma = np.hypot(8.,.424)
        def signal(v):
            return np.exp(-.5*(v/sigma)**2)/(np.sqrt(2*np.pi)*sigma*.001)
        for row in report["bounds"]:
            cap = row["per_disc_cap_kms"]
            exact = max(0.,signal(cap)-signal(6.-cap))
            self.assertLessEqual(row["lower_norm"],exact+1.e-10)
            self.assertGreaterEqual(row["feasible_norm"],exact-1.e-10)
            if cap <= 1.:
                self.assertGreater(row["lower_norm"],0.)
            if cap >= 3.:
                self.assertLess(row["lower_norm"],1.e-10)

    def test_projected_curvature_with_correlated_channels(self):
        from scipy.linalg import solve_triangular
        rng = np.random.default_rng(73)
        for align in (False,True):
            model,chol,a,_ = self.model(self.los,align)
            weights = solve_triangular(chol,rng.normal(size=len(a)),lower=True,trans="T")
            bound = model.curvature(weights)
            for _ in range(10):
                x, y = rng.normal(size=(2,12))
                value,jac = model(x)
                error = weights@(model(y)[0]-value-jac@(y-x))
                self.assertLessEqual(abs(error),.5*bound*np.sum((y-x)**2)+1.e-11)
