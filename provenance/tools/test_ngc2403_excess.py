import json
import unittest
import numpy as np

from ngc2403_excess import analyze, interval, required, KPC_M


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
