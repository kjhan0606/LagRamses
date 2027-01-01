"""Check the sign, dimensions and Fourier weights of the G451 gauge audit."""

import unittest

import numpy as np

from g451_ic_density_gauge import C_KM_S, accumulate, gauge_shift, spline, statistics


class DensityGaugeTest(unittest.TestCase):
    def test_density_and_signed_covariance(self):
        k = np.array([1., 1.5])
        cdm = k**2 * np.array([1., -.5]) / 3
        correction = gauge_shift(k, cdm, C_KM_S)
        np.testing.assert_allclose(correction, [1., -.5])
        moments = accumulate(k, np.array([3., 1.]), np.array([2., -1.]),
                             np.array([1., 2.]), correction)
        self.assertEqual(np.flatnonzero(moments[0]).tolist(), [1])
        result = statistics(moments[:, 1])
        self.assertAlmostEqual(result["correction_rms_over_synchronous_rms"], .5)
        self.assertAlmostEqual(result["fractional_density_variance_change"], 1.25)
        self.assertAlmostEqual(result["synchronous_density_convergence_correlation"], 4 / np.sqrt(91))
        self.assertAlmostEqual(result["covariance_change_over_synchronous_rms_product"], 2 / np.sqrt(91))

    def test_transfer_interpolation_preserves_slope_and_sign(self):
        k = np.array([1., 2., 4., 8.])
        wave = np.array([1.5, 3., 5.])
        np.testing.assert_allclose(spline(k, k**-2)(wave), wave**-2)
        signed = np.log(k / 2)
        np.testing.assert_allclose(spline(k, signed)(wave), np.log(wave / 2))


if __name__ == "__main__":
    unittest.main()
