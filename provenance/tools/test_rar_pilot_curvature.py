import unittest
import numpy as np
from rar_pilot_curvature import components, shares, analyze


class Curvature(unittest.TestCase):
    def setUp(self):
        self.r = np.geomspace(.5, 6, 7)
        self.w = np.diff(np.eye(7), n=3, axis=0)
        self.cov = np.exp(-abs(self.r[:,None]-self.r[None,:]))

    def test_quadratic(self):
        shape, parts = components(self.r, self.w[:2], self.cov)
        x = np.log10(self.r)
        gap = np.tile(2+x-x*x, (2,2,1))
        result = shares(gap, lambda t: np.zeros((1,1,len(t))), shape, parts)
        self.assertLess(result["nonquadratic_in_shape"]["upper"], 1e-24)
        self.assertIsNone(result["bend_in_nonquadratic"]["upper"])
        self.assertGreater(result["min_shape_node_squared"]["curvature"], 0)

    def test_partition(self):
        shape, parts = components(self.r, self.w[:2], self.cov)
        matrix = np.vstack(parts)
        gap = np.tile(self.cov@matrix.T@np.arange(1.,7.), (2,2,1))
        result = shares(gap, lambda t: np.zeros((1,1,len(t))), shape, parts)
        self.assertAlmostEqual(result["bend_in_nonquadratic"]["upper"],25/86)
        self.assertAlmostEqual(result["nonquadratic_in_shape"]["upper"],86/91)
        self.assertAlmostEqual(result["bend_in_shape"]["upper"],25/91)

        for key, expected in (("slope_in_shape",1/91), ("curvature_in_shape",4/91),
                              ("bend_after_slope",25/90)):
            for field in ("lower","sample_min","sample_max","upper"):
                self.assertAlmostEqual(result[key][field], expected)

    def test_pure_slope(self):
        shape, parts = components(self.r, self.w[:2], self.cov)
        gap = np.tile(4-2*np.log10(self.r), (2,2,1))
        result = shares(gap, lambda t: np.zeros((1,1,len(t))), shape, parts)
        self.assertAlmostEqual(result["slope_in_shape"]["lower"], 1.)
        for key in ("bend_after_slope", "bend_in_nonquadratic"):
            self.assertIsNone(result[key]["lower"])
            self.assertIsNone(result[key]["upper"])

    def test_mesh(self):
        anchors = {"mock":[dict(dmo_m200c_msun=m) for m in (1e10,2e10)]}
        def run(w, cells):
            return next(analyze(self.r, np.full(7,300.), np.array([20.,45.,27.,50.,36.,51.,47.]),
                                w, anchors, {"mock":self.cov}, cells))
        coarse, fine = (run(self.w[:2], n) for n in (8,64))
        for key in ("bend_in_shape","bend_in_nonquadratic","nonquadratic_in_shape",
                    "slope_in_shape","curvature_in_shape","bend_after_slope"):
            self.assertGreaterEqual(fine[key]["sample_min"], coarse[key]["lower"])
            self.assertLessEqual(fine[key]["sample_max"], coarse[key]["upper"])
            self.assertLessEqual(coarse[key]["denominator_distance_min_bounds"][0],
                                 fine[key]["denominator_distance_min_bounds"][1])
        self.assertEqual(run(self.w,8)["bend_in_nonquadratic"]["upper"],1.)

    def test_unbalanced(self):
        with self.assertRaises(ValueError):
            components(self.r, np.diff(np.eye(7),n=2,axis=0)[:1], self.cov)
