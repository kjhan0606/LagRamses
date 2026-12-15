import unittest
import numpy as np

from ddo154_balance import kernels,balance,evaluate


class IntervalDecision(unittest.TestCase):
    def test_discrete_settings(self):
        from ddo154_balance import interval_decision
        scores = dict(qumond=[3,5],baryons=[1,2])
        decide = lambda a,b: interval_decision(scores,[a,b])
        self.assertEqual(decide(3.5,4.5)["status"],"outside_both")
        self.assertEqual(decide(3.5,4.5)["nearest_qumond_distance"],.5)
        self.assertEqual(decide(2.2,2.4)["status"],"outside_both")
        self.assertEqual(decide(4,5)["qumond_indices"],[1])
        self.assertEqual(decide(4,5)["status"],"above_halo_ceiling_with_qumond_overlap")
        self.assertEqual(decide(2+1e-9,3)["status"],"inconclusive")
        self.assertEqual(decide(-3,1)["status"],"no_qumond_overlap")
        scores["baryons"][0] = 3-1e-9
        self.assertEqual(decide(4,5)["status"],"no_common_threshold")

    def test_invalid_domain(self):
        from ddo154_balance import interval_decision
        for q,b,limits in [([],[],[1,2]),([1],[1,2],[1,2]),([1],[2],[2,1]),
                           ([np.nan],[1],[1,2]),([1],[1],[1,np.inf])]:
            with self.assertRaises(ValueError):
                interval_decision(dict(qumond=q,baryons=b),limits)


class Precision(unittest.TestCase):
    def test_two_sided_band(self):
        from ddo154_balance import precision_ranges
        # Score (10 +/- t)^2. Q enters at .25, halo touches at .75.
        scores = dict(qumond=[10.25**2,10.5**2],baryons=[9.25**2,80])
        out = precision_ranges(scores,[1,0],[10,4],[1,.5])
        self.assertEqual(out["both"]["inclusive_range"],[.25,.749999])
        self.assertEqual(out["both"]["first_indices"],[0])
        self.assertEqual(out["both"]["last_indices"],[0,1])
        self.assertEqual(out["rotation_only"],out["both"])
        self.assertIsNone(out["dispersion_only"]["inclusive_range"])

    def test_signed_weights(self):
        from ddo154_balance import precision_ranges
        # The lower endpoint uses the larger dispersion for a negative weight.
        scores = dict(qumond=[84],baryons=[100-4.25**2])
        out = precision_ranges(scores,[1,-1],[10,4],[1,.5])
        self.assertIsNone(out["rotation_only"]["inclusive_range"])
        self.assertIsNone(out["dispersion_only"]["inclusive_range"])
        # Leave a smaller nonzero rotation error fixed at 0.01.
        scores["baryons"] = [9.99**2-4.25**2]
        out = precision_ranges(scores,[1,-1],[10,4],[.01,.5])
        self.assertEqual(out["dispersion_only"]["inclusive_range"],[0,.499999])
        self.assertEqual(out["both"]["inclusive_range"][0],0.)

    def test_abstentions(self):
        from ddo154_balance import precision_ranges
        for q,b,status in [(99,99,"no_common_threshold"),(130,90,"no_qumond_at_full_errors"),
                           (120,99,"no_joint_range_on_grid")]:
            out = precision_ranges(dict(qumond=[q],baryons=[b]),[1,0],[10,4],[1,.5])
            self.assertEqual(out["both"]["status"],status)
        with self.assertRaises(ValueError):
            precision_ranges(dict(qumond=[1],baryons=[0]),[1,0],[10,4],[1,4])


class Pressure(unittest.TestCase):
    def test_linear_pressure_and_constant_offset(self):
        r = np.linspace(1,7,21)
        mass,p = kernels(r,np.array([[0.,2.],[8.,2.]]),[2.,4.,6.],1.)
        np.testing.assert_allclose(p@np.ones_like(r),0.,atol=1e-13)
        np.testing.assert_allclose(p@(20.-2*r),2*(mass@r),rtol=1e-12)
        out = balance(mass,p,100+r,20.-2*r,100-r)
        np.testing.assert_allclose(out["minus_observed_v2"],0.,atol=1e-12)
        np.testing.assert_allclose(p@r,-mass@r,atol=1e-12)

    def test_surface_density_step(self):
        # At R=3 the jump from 2 to 1 contributes 3^2 times the unit variance.
        r = np.arange(1.,6.)
        gas = np.array([[0.,2.],[3-1e-7,2.],[3+1e-7,1.],[6.,1.]])
        m,p = kernels(r,gas,[3.],1.)
        norm = 3*3*8/15-1/6
        self.assertAlmostEqual(p.sum(),9/norm,places=10)
        self.assertEqual(balance(m,p,r*0+1,r*0+2,r)["nonpositive_indices"],[0])
        with self.assertRaises(ValueError):
            kernels(r,gas,[1.],1.)

    def test_native_windows(self):
        t = np.zeros((26,12))
        t[:,0] = np.arange(15,391,15)
        t[:,[2,3,4,8]] = [30.,1.,6.,8.]
        r = t[3:24,0]*4040*np.pi/648000
        out = evaluate(r,np.array([[0.,5.],[8.,5.]]),t,{"qumond":(900+r,50-r)})
        for case in out["windows"]:
            rows = case["models"]["qumond"]
            np.testing.assert_allclose(case["published_drift_v2"],36.)
            np.testing.assert_allclose(rows["vertical_equilibrium"]["minus_observed_v2"],0.,atol=1e-11)
            np.testing.assert_allclose(rows["iorio_dispersion"]["pressure_v2"],0.,atol=1e-11)

    def test_shape_overlap_and_ordering(self):
        t = np.zeros((26,12))
        t[:,0] = np.arange(15,391,15)
        t[:,[2,3,4,8]] = [30.,1.,6.,8.]
        r = t[3:24,0]*4040*np.pi/648000
        gas = np.array([[0.,5.],[8.,5.]])
        models = {"qumond":(900+r,50-r),"halo":(1800+0*r,50+r)}
        out = evaluate(r,gas,t,models)
        for case in out["windows"]:
            shape = case["shape"]
            m,_ = kernels(r,gas,r[4:17:2],case["half_width_arcsec"]*4040*np.pi/648000)
            c = np.array(shape["rotation_cov_dex2"]["independent"])
            np.testing.assert_allclose(c,(m@m.T)*(2/(30*np.log(10)))**2,atol=1e-17)
            self.assertGreater(c[0,1],0)
            self.assertEqual(c[0,-1],0)
            gaps = shape["nfw_minus_qumond_distance2"]["halo"]
            for label in shape["rotation_cov_dex2"]:
                self.assertLess(gaps["no_pressure"][label],0)
                self.assertGreater(gaps["vertical_equilibrium"][label],0)
                self.assertAlmostEqual(shape["shape_distance"]["halo"]["published_drift"][label],0)
        t[:,4] = 35
        case = evaluate(r,gas,t,models)["windows"][0]
        self.assertIsNone(case["shape"]["nfw_minus_qumond_distance2"]["halo"]["published_drift"])
        t[10,3] = 0
        with self.assertRaises(ValueError):
            evaluate(r,gas,t,models)

    def test_common_box_corners(self):
        from itertools import product
        from ddo154_balance import shared_bounds
        q,n = np.array([1.,-2.]),np.array([-3.,4.])
        m,p = np.array([[1.,2.],[1.,-1.]]),np.array([[-2.,1.],[3.,2.]])
        v,e = np.array([10.,5.,3.,2.]),np.array([1.,2.,.5,.25])
        result = shared_bounds(q,n,m,p,v[:2],e[:2],v[2:],e[2:])
        losses = []
        for signs in product((-1,1),repeat=4):
            change = (v+e*signs)**2-v**2
            shift = m@change[:2]+p@change[2:]
            losses.append(np.sum((n-shift)**2-(q-shift)**2))
        np.testing.assert_allclose(result["joint"],[min(losses),max(losses)])
        self.assertEqual(result["ordering"],"undetermined")
        with self.assertRaises(ValueError):
            shared_bounds(q,n,m,p,v[:2],e[:2],v[2:],v[2:]+1)

    def test_shared_cancellation(self):
        from ddo154_balance import shared_bounds
        m = np.ones((2,1))
        result = shared_bounds([0,0],[1,-1],m,m,[30],[3],[8],[2])
        self.assertEqual(result["joint"],[2.,2.])
        self.assertEqual(result["ordering"],"qumond")

    def test_closure_dependence(self):
        t = np.zeros((26,12))
        t[:,0] = np.arange(15,391,15)
        t[:,[2,3,4,8,9]] = [30.,1.,6.,8.,.5]
        r = t[3:24,0]*4040*np.pi/648000
        models = {"qumond":(900+r,50-r),"halo":(900+r**2,60-r)}
        w = [[1,-2,1,0,0,0,0],[0,0,0,0,1,-2,1]]
        result = evaluate(r,np.array([[0.,5.],[8.,5.]]),t,models,w)
        for case in result["windows"]:
            observed,virial = case["bend_loss_bounds_v4"]
            self.assertEqual(virial["both"]["joint"],virial["both"]["rotation_only"])
            for trial in virial["log_acceleration"]["both"]["trials"]:
                np.testing.assert_allclose(trial["dispersion_kms"],8.)
            self.assertNotEqual(observed["both"]["joint"],observed["both"]["rotation_only"])

    def test_box_can_break_streaming(self):
        from ddo154_balance import bend_bounds
        rows = np.zeros((7,12))
        rows[:,[2,3,8,9]] = [20.,1.,8.,1.]
        entry = dict(minus_observed_v2=np.zeros(7),streaming_v2=np.full(7,16.))
        item = dict(models={name:dict(iorio_dispersion=entry,vertical_equilibrium=entry)
                            for name in ("qumond","halo")})
        w = [[1,-2,1,0,0,0,0],[0,0,0,0,1,-2,1]]
        obs,virial = bend_bounds(item,np.eye(7),np.eye(7),w,rows)
        self.assertEqual(obs["status"],"nonpositive_in_box")
        self.assertNotIn("both",obs)
        self.assertEqual(virial["status"],"compared")

    def test_one_anisotropy_for_rotation_and_width(self):
        from ddo154_balance import joint_support
        rows = np.zeros((2,12))
        rows[:,[2,3,8,9]] = [10.,1.,4.,.25]
        # With k=4 the pressure term removes 16, and edge-on width is 4.
        out = joint_support(np.eye(2),np.eye(2),np.full(2,116.),np.full(2,4.),rows,90.)
        self.assertEqual(out["isotropic"]["status"],"outside")
        fit = out["constant_ratio"]
        self.assertAlmostEqual(fit["dilation_v2"],0.)
        self.assertAlmostEqual(fit["radial_over_vertical_variance"],4.)
        np.testing.assert_allclose(fit["rotation_kms"],10.)
        # A face-on width is independent of k.
        face = joint_support(np.eye(2),np.eye(2),np.full(2,116.),np.full(2,4.),rows,0.)
        self.assertAlmostEqual(face["constant_ratio"]["dilation_v2"],12/(16-3.75**2))

    def test_shared_native_rotation_and_boundary(self):
        from ddo154_balance import joint_support
        rows = np.zeros((1,12))
        rows[:,[2,3,8,9]] = [10.,1.,4.,.25]
        mass = np.ones((2,1))
        out = joint_support(mass,np.zeros_like(mass),np.array([121.]),np.array([16.]),rows)
        self.assertEqual(out["isotropic"]["status"],"boundary")
        # Each window fits separately at k=1, but would need a different rotation.
        out = joint_support(mass,np.array([[0.],[1.]]),np.array([100.]),np.array([16.]),rows)
        self.assertEqual(out["isotropic"]["status"],"infeasible_even_without_error_bounds")
        self.assertEqual(out["constant_ratio"]["status"],"outside")

    def test_radial_variation_and_projection(self):
        from ddo154_balance import joint_support
        rows = np.zeros((2,12))
        rows[:,[2,3,8,9]] = [[10.,.1,2.,.05],[10.,.1,4.,.05]]
        mass = np.array([[1.,0.],[0.,1.],[.25,.75]])
        pressure = mass@np.array([[1.,-1.],[-1.,1.]])
        # At 45 degrees, vertical variance 4 and radial variances 4 and 28
        # give squared line widths 4 and 16. A shared ratio cannot fit both.
        result = joint_support(mass,pressure,np.array([76.,124.]),np.full(2,4.),rows,45.)
        self.assertEqual(result["constant_ratio"]["status"],"outside")
        free = result["variable_ratio"]
        self.assertAlmostEqual(free["dilation_v2"],0.)
        np.testing.assert_allclose(free["radial_over_vertical_variance"],[1.,7.])
        np.testing.assert_allclose(free["projected_dispersion_kms"],[2.,4.])
        np.testing.assert_allclose(free["rotation_kms"],10.)

    def test_shared_rotation_separated_by_width(self):
        from ddo154_balance import support_gap
        rows = np.zeros((1,12))
        rows[:,[2,3,8,9]] = [10.,.1,5.,.2]
        # Two identical windows must count once. x + u = G and w = (u + D)/2.
        # A change of 12 in G shifts 0.5*x + w by 6. Both interval widths are 4.
        m = np.ones((2,1))
        q = np.array([100.]),np.array([4.])
        halo = np.array([112.]),np.array([4.])
        out = support_gap(m,m,q,halo,rows,45.)
        self.assertAlmostEqual(out["rotation"]["upper"],0.)
        self.assertAlmostEqual(out["joint"]["upper"],1.)
        self.assertAlmostEqual(out["joint"]["lower"],1.)
        self.assertAlmostEqual(out["joint"]["rotation_weights"][0],-1/12)
        self.assertAlmostEqual(out["joint"]["width_weights"][0],-1/6)
        # Opposite vertical change exactly cancels the radial difference.
        q = np.array([100.]),np.array([16.])
        same = support_gap(m,m,q,halo,rows,45.)
        self.assertAlmostEqual(same["joint"]["upper"],0.)
        self.assertAlmostEqual(same["joint"]["lower"],0.)
        edge = support_gap(m,m,q,halo,rows,90.)
        self.assertAlmostEqual(edge["joint"]["lower"],1.5)

    def test_positive_variance_can_raise_gap(self):
        from ddo154_balance import support_gap
        m = np.eye(1)
        rows = np.zeros((1,12))
        rows[:,[2,3,8,9]] = [10.,.1,5.,.2]
        q = np.array([1.]),np.array([40.])
        halo = np.array([1.]),np.array([4.])
        result = support_gap(m,m,q,halo,rows,45.)["joint"]
        self.assertGreater(result["upper"],result["lower"])
        self.assertAlmostEqual(result["upper"],17.5/4)
        self.assertAlmostEqual(result["lower"],3.)

    def test_overlapping_window_force_budget(self):
        t = np.zeros((26,12))
        t[:,0] = np.arange(15,391,15)
        t[:,[2,3,4,8,9]] = [30.,1.,6.,8.,.5]
        r = t[3:24,0]*4040*np.pi/648000
        models = {"qumond":(900+r,50-r),"halo":(900+r**2,60-r)}
        out = evaluate(r,np.array([[0.,5.],[8.,5.]]),t,models)
        gap = out["support_gaps"]["halo"]["joint"]
        self.assertEqual(len(gap["window_weights"]),14)
        self.assertEqual(len(gap["width_weights"]),21)
        self.assertAlmostEqual(sum(gap["radial_by_window"])+sum(gap["vertical_by_window"]),gap["lower"])
        self.assertAlmostEqual(120*np.linalg.norm(gap["rotation_weights"],1)
                               +16*np.linalg.norm(gap["width_weights"],1),1.)
        self.assertGreater(gap["lower"],0.)
        self.assertLessEqual(gap["lower"],gap["upper"]+1.e-7)

    def test_all_spherical_columns(self):
        from ddo154_balance import spherical_support
        m = np.eye(2)
        p = np.array([[1.,-1.],[-1.,1.]])
        rows = np.zeros((2,12))
        rows[:,[2,3,8,9]] = [10.,.1,5.,.2]
        baryons = np.full(2,90.),np.full(2,4.)
        edges = np.array([1.,2.])
        basis = np.array([[1.,1.],[.5,2.],[.2,.2],[.1,.2]])
        def compare(extra):
            q = np.split(np.concatenate(baryons)+extra,2)
            return spherical_support(m,p,q,baryons,edges,basis,rows,45.)
        same = compare(basis@np.array([3.,7.]))
        self.assertAlmostEqual(same["upper"],0.)
        different = compare(np.array([1.,20.,0.,0.]))
        self.assertGreater(different["lower"],0.)
        lo,hi = different["observation"]["interval"]
        self.assertAlmostEqual(hi-lo,1.)
        self.assertLessEqual(lo,different["observation"]["score"])
        self.assertGreaterEqual(hi,different["observation"]["score"])
        self.assertAlmostEqual(different["qumond_score"]-different["halo_score_ceiling"],different["lower"])
        self.assertAlmostEqual(different["lower"],different["relaxed_minimum"])
        self.assertLessEqual(different["lower"],different["upper"]+1.e-7)
        score = np.array(different["window_weights"])@np.column_stack((m,p))*.5
        self.assertTrue(np.all(score@basis<=1e-12))
        self.assertAlmostEqual(score@np.array([1.,20.,0.,0.]),different["lower"])

    def test_native_spherical_mixture(self):
        from ddo154_column import sphere_basis
        t = np.zeros((26,12))
        t[:,0] = np.arange(15,391,15)
        t[:,[2,3,4,8,9]] = [30.,1.,6.,8.,.5]
        r = t[3:24,0]*4040*np.pi/648000
        z = np.linspace(.1,2.,8)
        edges,basis = sphere_basis(r,z,z/8)
        baryons = (500+r,30-r)
        q = np.split(np.concatenate(baryons)+basis[:,[2,67,-1]]@[3.,5.,1.],2)
        result = evaluate(r,np.array([[0.,5.],[8.,5.]]),t,{"qumond":q},
                          sphere=(baryons,edges,basis))["spherical_support"]
        self.assertLess(result["upper"],1.e-6)

    def test_common_pressure_threshold(self):
        from ddo154_balance import common_projection
        rows = np.zeros((2,12))
        rows[:,[2,3,8,9]] = [10.,.1,5.,.2]
        m,p = np.eye(2),np.zeros((2,2))
        sphere = np.ones((4,1))
        base = np.array([100.,100.,4.,4.])
        def case(label,diff,shift=0.,balls=sphere):
            b = base+np.array([shift,0.,0.,0.])
            return label,b+[10+diff,10.,0.,0.],b,balls,[.125,-.125]
        def compare(*cases):
            return common_projection(m,p,rows,cases,90.)
        out = compare(case("a",8.),case("b",12.,4.))
        self.assertAlmostEqual(out["lower"],.5)
        self.assertAlmostEqual(out["relaxed_optimum"],.5)
        self.assertAlmostEqual(out["midpoint"],.75)
        self.assertAlmostEqual(out["frozen"][0]["gap"],.5)
        # Each setting separates by itself, but the baselines move past one another.
        left,right = case("a",8.),case("b",8.,12.)
        self.assertGreater(compare(left)["lower"],0.)
        self.assertGreater(compare(right)["lower"],0.)
        both = compare(left,right)
        self.assertIsNone(both["midpoint"])
        self.assertAlmostEqual(both["relaxed_optimum"],0.)
        # A ray present only in the second setting breaks the first certificate.
        added = case("c",8.,balls=np.array([[2.],[1.],[1.],[1.]]))
        self.assertIsNone(compare(left,added)["frozen"][0]["gap"])
        with self.assertRaises(ValueError):
            compare(left,left)

    def test_common_native_pressure_windows(self):
        import json
        from ddo154_balance import common_projection
        from ddo154_column import sphere_basis
        rows = np.zeros((21,12))
        rows[:,[2,3,8,9]] = [30.,1.,8.,.5]
        r = np.linspace(1.,7.,21)
        gas = np.array([[0.,5.],[8.,4.]])
        ops = [kernels(r,gas,r[4:17:2],width) for width in (.6,1.2)]
        mass,pressure = (np.vstack(values) for values in zip(*ops))
        settings = []
        for j,height in enumerate((.2,.65)):
            z = height*np.arange(1,9)
            edges,basis = sphere_basis(r,z,z/8)
            b = np.r_[400+r,30-r]
            q = b+basis[:,[5,27,60]]@[1.,2.,3.]
            settings.append(((height,64,256),q,b,basis,np.zeros(14)))
        out = common_projection(mass,pressure,rows,settings)
        self.assertIsNone(out["midpoint"])
        self.assertLess(out["relaxed_optimum"],1.e-7)
        self.assertEqual(len(out["rotation_weights"]),21)
        json.dumps(out,allow_nan=False)
