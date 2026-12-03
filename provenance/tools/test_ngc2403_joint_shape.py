"""Independent ring-space checks for overlapping rotation-curve contrasts."""

import unittest

import numpy as np
from scipy.optimize import linprog

from ngc2403_joint_shape import box_contact, closest_model_pair, contrasts, interval_triplets, scores, shape_coordinates


class JointShapeTest(unittest.TestCase):
    def test_ring_space_and_error_boxes(self):
        r = np.array([1., 1.4, 1.55, 1.8, 2.1, 2.5, 3., 3.6, 4.2, 4.7, 5.1, 5.7, 6.1])
        x = np.log10(r)
        sigma = 0.01 + r/200
        correlation = .3*np.eye(len(r)) + .7*np.exp(-abs(r[:, None]-r[None, :]))
        L = np.linalg.cholesky(sigma[:, None]*correlation*sigma[None, :])
        q = np.sin(r)*.1
        halo = np.cos(r)*.05
        observed = .55*q + .45*halo + .03*np.sin(3*r)
        for width in (None, 2.):
            W, labels = contrasts(r, width)
            X = np.column_stack([column for group in np.unique(labels)
                                 for column in (labels == group, (labels == group)*x)])
            Xw = np.linalg.solve(L, X)

            def profiled_norm(vector):
                scaled = np.linalg.solve(L, vector)
                return np.linalg.norm(scaled-Xw @ np.linalg.lstsq(Xw, scaled, rcond=None)[0])

            # All stride-one contrasts, repeated contrasts, and all three strides
            # span the same observable subspace.
            for windows in (W, np.vstack([W,W]), contrasts(r,width,strides=(1,))[0]):
                T = shape_coordinates(windows, L)
                result = scores(T, observed, q, halo)
                np.testing.assert_allclose(T @ L @ L.T @ T.T, np.eye(len(T)), atol=2e-12)
                np.testing.assert_allclose(T @ X, 0., atol=3e-12)
                self.assertAlmostEqual(result['model_distance'], profiled_norm(q-halo))
                self.assertAlmostEqual(result['chi2_qumond'], profiled_norm(observed-q)**2)
                self.assertAlmostEqual(result['chi2_nfw_minus_qumond'],
                                       profiled_norm(observed-halo)**2-profiled_norm(observed-q)**2)

            # Directly solve |q-n-X b| <= 2 t sigma in each ring.
            bounds = box_contact(interval_triplets(r, labels, sigma), r, q-halo)
            A = np.vstack([np.column_stack([X,-2*sigma]), np.column_stack([-X,-2*sigma])])
            fit = linprog([0.]*X.shape[1]+[1.], A_ub=A, b_ub=np.r_[q-halo,halo-q],
                          bounds=[(None,None)]*X.shape[1]+[(0,None)], method='highs')
            self.assertTrue(fit.success)
            self.assertAlmostEqual(bounds['box_contact'], fit.fun)
            self.assertLess(bounds['left_kpc'], bounds['middle_kpc'])
            self.assertLess(bounds['middle_kpc'], bounds['right_kpc'])

    def test_exact_pair_overlap_can_require_different_stellar_normalizations(self):
        qumond = np.array([[0., 0.], [3., 0.]])
        halo = np.array([[3., 0.], [.5, 0.]])
        shared = np.eye(2, dtype=bool)
        self.assertEqual(closest_model_pair(qumond, halo, shared), (1, 1, 2.5))
        self.assertEqual(closest_model_pair(qumond, halo, np.ones_like(shared)), (1, 0, 0.))
        with self.assertRaisesRegex(ValueError, "No admissible pairing"):
            closest_model_pair(qumond, halo, np.zeros_like(shared))

    def test_no_shape_with_two_rings_per_bin(self):
        r = np.array([1., 1.1, 2., 2.2, 3.])
        W, labels = contrasts(r, 1.)
        self.assertEqual(shape_coordinates(W, np.eye(len(r))).shape, (0, len(r)))
        result = box_contact(interval_triplets(r, labels, np.ones(len(r))), r, r**2)
        self.assertEqual(result['box_contact'], 0.)
        self.assertIsNone(result['middle_kpc'])


if __name__ == "__main__":
    unittest.main()
