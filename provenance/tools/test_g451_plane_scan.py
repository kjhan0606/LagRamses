import unittest
import numpy as np

from g451_plane_scan import normals, radial, combine, classify, ring_directions


class PlaneTests(unittest.TestCase):
    def test_hemisphere(self):
        for n in (12, 24):
            axes, w = normals(n)
            self.assertEqual(len(w), n*n)
            self.assertAlmostEqual(w.sum(), 1.)
            np.testing.assert_allclose((axes.T*w) @ axes, np.eye(3)/3, atol=1.e-14)
        with self.assertRaises(ValueError):
            normals(5)

    def test_central_subtraction_and_quadrupole(self):
        axes, _ = normals(4)
        rays = np.array([ring_directions(axis, 128)[1] for axis in axes])
        centre = np.array([5., -2., 7.])
        for tensor in (np.eye(3), -np.eye(3), np.array([[1., 2., 0.], [2., 3., 1.], [0., 1., -4.]])):
            result = radial(centre, centre - rays @ tensor, rays)
            expected = .5*(np.trace(tensor) - np.sum((axes @ tensor)*axes, axis=1))
            np.testing.assert_allclose(result, np.repeat(expected[:, None], 3, axis=1), atol=2.e-14)

    def test_fixed_field_or_peak(self):
        cases = np.array([[1., -1.], [1., 1.]])[:, :, None, None]*np.ones((2, 2, 4, 3))
        result = combine(cases, np.ones((2, 2, 4), bool), np.ones(4)/4)
        for name, pair in zip(("fields_at_peak_l", "fields_at_peak_q", "peaks_in_field_l", "peaks_in_field_q"),
                              ("in_in", "out_in", "in_out", "in_in")):
            self.assertEqual(result[name]["all_resolved"][pair], 1.)

    def test_resolution_and_angular_instability(self):
        values = np.ones((2, 4, 3))
        values[0, 1, 1] = -1.
        values[1, 2, :] = 0.
        ok = np.ones((2, 4), bool)
        ok[1, 3] = False
        result = classify(values, ok, np.array([.1, .2, .3, .4]))
        self.assertEqual(result["unresolved"], .4)
        self.assertEqual(result["offset_sensitive"], .2)
        self.assertEqual(result["all_resolved"]["zero"], .3)
        self.assertEqual(result["same_sign_at_both_offsets"]["in_in"], .1)
        values[0, 0, 0] = np.nan
        with self.assertRaises(ValueError):
            classify(values, ok, np.ones(4)/4)
