import unittest
import numpy as np
from scipy.sparse import eye

from ngc1744_beam_null import contrasts, RADII, contrast_weights
from ngc1744_beam_transfer import apertures
from ngc1744_lopsided import basis, response, sensitivity


class LopsidedTest(unittest.TestCase):
    def test_even_projection(self):
        points = np.array([[0.,0.],[32.,0.],[0.,32.],[22.,-13.]])
        values = basis(points)
        np.testing.assert_allclose(values,basis(-points))
        np.testing.assert_array_equal(values[0],0.)
        self.assertAlmostEqual(values[1,:,0].sum(),.5*np.sin(np.deg2rad(62)))
        self.assertAlmostEqual(values[2,:,3].sum(),.5*np.sin(np.deg2rad(62)))

    def test_direction_and_worst_case(self):
        points = apertures().reshape(-1,2)
        idx,_ = contrast_weights(np.log10(RADII),2)
        w = np.arange(1.,10.)
        matrix = response(points,eye(286),RADII[idx])
        v = np.tensordot(w,matrix,axes=1)
        coeff = v / np.linalg.norm(v,axis=-1,keepdims=True)
        projected = basis(points).reshape(286,-1)@coeff.ravel()
        signal = np.array([r["los_sum_kms"] for r in contrasts(projected.reshape(2,13,11),0.)])
        result = sensitivity(w,matrix,2.)
        self.assertAlmostEqual(2*(w@signal),result["m1_loss_per_kms"])
        self.assertAlmostEqual(result["m1_zero_margin_kms"]*(w@signal),1.)
        self.assertIsNone(sensitivity(w,matrix,0.)["m1_zero_margin_kms"])

    def test_empty_support(self):
        points = apertures().reshape(-1,2)
        self.assertEqual(response(points,eye(286),np.empty((0,3))).shape,(0,3,2,2))
