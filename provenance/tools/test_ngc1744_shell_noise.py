import json
import unittest

import numpy as np
from scipy.stats import norm

from ngc1744_shell_noise import RADII, apertures, forecast, sensitivity


class Noise(unittest.TestCase):
    def test_common_offset_and_two_sightlines(self):
        self.assertEqual(sensitivity(np.ones((4,4)))["ordering_cost_change"],0.)
        for rho in (-1.,0.,.5):
            cov = np.array([[1.,rho],[rho,1.]])
            expected = norm.ppf(.975)*np.sqrt(2*(1-rho))
            for shift in (0.,17.):
                fit = sensitivity(cov+shift)
                self.assertAlmostEqual(fit["ordering_cost_change"],expected)
                self.assertAlmostEqual(fit["residual_change"],expected/2)

    def test_indefinite(self):
        with self.assertRaises(ValueError):
            sensitivity(np.array([[1.,2.],[2.,1.]]))

    def test_shared_mask(self):
        points = apertures()[:,[5,9]].reshape(-1,2)
        flux = np.ones(len(points))
        flux[0] = 0.
        result = forecast(points,flux,np.eye(2)*.01,np.eye(2)*.02)
        json.dumps(result,allow_nan=False)
        self.assertEqual(result["radii_kpc"],RADII[[9]].tolist())
        self.assertEqual(result["apertures"],22)
        self.assertEqual(result["contributing_pixels"],22)
        self.assertGreater(result["worst_ordering_cost_change_per_unit_pixel_sd"],0.)
