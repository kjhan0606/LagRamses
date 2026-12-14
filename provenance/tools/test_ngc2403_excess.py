import json
import unittest
import numpy as np

from ngc2403_excess import analyze, pair_accuracy, interval, required, KPC_M, SphericalEnvelope


class Excess(unittest.TestCase):
    def test_nonadjacent_conflict(self):
        # Middle ring can fit either neighbour separately.
        self.assertIsNone(interval(np.array([1.,1.,3.]), np.array([2.,5.,4.]),
                                   np.ones(3), geometry=(1.,1.)))

    def test_nonnegative(self):
        self.assertIsNone(interval(np.ones(2), np.ones(2), np.array([2.,1.])))

    def test_shared_scale(self):
        self.assertIsNone(interval(np.ones(2), np.ones(2), np.zeros(2), np.array([.98,1.02])))
        np.testing.assert_allclose(interval(np.array([2.,1.]), np.array([2.,1.]),
                                           np.array([1.5,.5]), geometry=(.8,1.2)), [1.,1.2])

    def test_minimum(self):
        # Both speeds must reach 11 at the same scale.
        result = required(np.ones(2), np.array([10.,12.]), np.ones(2),
                          np.zeros(2), np.full(2,121.e6/KPC_M))
        self.assertAlmostEqual(result["min_error_multiplier"], 1.)

    def test_fixed_pair_accuracy(self):
        from scipy.stats import norm
        # One residual at the envelope versus all residuals saturating it.
        target = np.full(64,10.)
        sigma = np.linspace(1.,2.,64)
        for count in (1,64):
            h = target.copy()
            h[:count] += sigma[:count]*.02
            info = pair_accuracy(target,h,sigma)
            self.assertAlmostEqual(info["accuracy_upper"],norm.cdf(.01*np.sqrt(count)))
            self.assertAlmostEqual(info["envelope_accuracy_upper"],norm.cdf(.08))
            # Adding a common random offset cannot increase separability.
            cov = np.diag(sigma**2)+np.ones((64,64))
            d2 = (h-target)@np.linalg.solve(cov,h-target)
            self.assertLess(norm.cdf(np.sqrt(d2)/2),info["accuracy_upper"])
            scaled = pair_accuracy(target,h,sigma,independent_floor=.5)
            self.assertAlmostEqual(scaled["accuracy_upper"],norm.cdf(.02*np.sqrt(count)))
        self.assertEqual(pair_accuracy(target,target,sigma)["accuracy_upper"],.5)
        with self.assertRaises(ValueError):
            pair_accuracy(target,target,sigma*0)

    def test_pipeline(self):
        names = "stellar_ml radius_kpc vobs sigma_vobs vbar vqumond vnfw gbar_m_s2".split()
        data = np.ones((4,64), dtype=[(name,float) for name in names])
        r = np.arange(64)*.3+1
        data["stellar_ml"] = np.array([.29,.41,.5,.7])[:,None]
        data["radius_kpc"] = r
        data["vbar"] = 20*np.sqrt(r)
        data["vqumond"] = data["vobs"] = np.sqrt(400*r+r**2)
        data["vnfw"] = np.sqrt(400*r+100)
        data["gbar_m_s2"] = 400.e6/KPC_M
        first = analyze(data.ravel())
        json.dumps(first, allow_nan=False)
        self.assertGreater(first["counts"]["0.0"], 0)
        self.assertTrue(all(min(p["qumond"])>0>max(p["nfw"]) for p in first["pairs"]))
        self.assertLess(first["all_rings"][0]["qumond"]["min_error_multiplier"], 1.e-10)
        data["vobs"] *= 1.4
        second = analyze(data.ravel())
        for key in ("radii_kpc","strides","worst_offset_dex"):
            self.assertEqual([p[key] for p in first["pairs"]], [p[key] for p in second["pairs"]])
        data["vobs"][0,1] += 1
        with self.assertRaises(ValueError):
            analyze(data.ravel())

    def test_against_explicit_halo_linear_program(self):
        from scipy.optimize import linprog
        rng = np.random.default_rng(192)
        eye = np.eye(5)
        for _ in range(40):
            low = rng.uniform(0,2,5)
            high = low+rng.uniform(.1,3,5)
            b = rng.uniform(0,1,5)
            matrix = np.vstack([np.c_[low,-eye], np.c_[-high,eye],
                                np.c_[np.zeros(4),np.diff(eye,axis=0)]])
            rhs = np.r_[b,-b,np.zeros(4)]
            limits = [(.7,1.3)]+[(0,None)]*5
            actual = interval(low,high,b,geometry=limits[0])
            for sign in (1,-1):
                result = linprog(np.r_[sign,np.zeros(5)],matrix,rhs,bounds=limits)
                if actual is None:
                    self.assertEqual(result.status,2)
                else:
                    self.assertTrue(result.success)
                    self.assertAlmostEqual(result.x[0],actual[0 if sign==1 else 1])


class Density(unittest.TestCase):
    def test_kuzmin_exact_match(self):
        r = np.geomspace(.05, 30, 64)
        model = SphericalEnvelope(r)
        for strength in (1.e-4, 1., 1.e3):
            x = strength/(1+r*r)
            b = 1.2e-10*r*x/np.hypot(1.,r)
            q = b*(.5+np.sqrt(.25+1/x))
            v = np.sqrt(q*r*KPC_M/1.e6)
            fit = model.fit(v, np.ones_like(v), b, (1.,1.))
            self.assertLess(fit["min_error_multiplier"], 1.e-9)
            np.testing.assert_allclose(fit["halo_m_s2"], q-b, rtol=1.e-10, atol=0.)

    def test_core_and_empty_shell(self):
        r = np.array([1.,2.,4.])
        model = SphericalEnvelope(r)
        # Sharp outer truncation with an empty last shell.
        np.testing.assert_allclose(model.minimum(r*np.array([1.,1.,.125])), [1.,2.,.5])
        np.testing.assert_allclose(model.minimum(np.array([-3.,-2.,-1.])), 0.)
        # A dense outer shell forces the interior up to a uniform core.
        np.testing.assert_allclose(model.minimum(np.array([0.,0.,4.])), r)

    def test_interior_dip(self):
        r = np.array([1.,2.,3.])
        mass = np.array([4.,5.,16.])
        expected = [4.,4.+12.*7/26,16.]
        np.testing.assert_allclose(SphericalEnvelope(r).minimum(mass/r**2)*r**2, expected)

    def test_independent_uniform_ball_basis(self):
        from scipy.optimize import linprog
        rng = np.random.default_rng(624)
        for _ in range(32):
            r = np.cumsum(rng.uniform(.3,2.,7))
            # Any descending density is a nonnegative sum of uniform balls.
            response = np.minimum.outer(r,r)**3/r[:,None]**2
            g = rng.uniform(-1.,4.,7)
            check = linprog(response.sum(axis=0),-response,-g)
            self.assertTrue(check.success)
            np.testing.assert_allclose(SphericalEnvelope(r).minimum(g),
                                       response@check.x, atol=1.e-10)

    def test_shared_scale_with_constant_core(self):
        r = np.array([1.,2.,3.])
        b = np.full(3,1.e-10)
        v = np.sqrt((b+r*1.e-10)*r*KPC_M/1.e6/1.05)
        result = SphericalEnvelope(r).fit(v,np.ones(3),b,(.9,1.1))
        self.assertAlmostEqual(result["feasible_scale"][0],1.05)
        self.assertEqual(result["min_error_multiplier"],0.)
