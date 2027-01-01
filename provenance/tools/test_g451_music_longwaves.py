"""Exercise the spectral check at, below, and just above the cutoff."""

import unittest

import numpy as np

from g451_music_longwaves import LIMITS, spectral_error


class LongWaveMeasurement(unittest.TestCase):
    def waves(self):
        p = np.arange(24) * 2 * np.pi / 24
        base = np.sin(p)[None, None, :] + np.cos(8 * p)[:, None, None]
        discarded = np.cos(8 * p[:, None, None] + p[None, :, None]) * .05
        reference = np.broadcast_to(base + discarded, (24, 24, 24))
        trial = np.broadcast_to(base, reference.shape)
        return reference, trial

    def axial_coefficients(self, volume):
        coefficients = np.fft.rfftn(volume, axes=(0, 1, 2))
        return np.array([coefficients[0, 0, 8], coefficients[0, 8, 0], coefficients[8, 0, 0]])

    def test_cutoff_is_radial_and_inclusive(self):
        reference, trial = self.waves()
        native = [self.axial_coefficients(volume) for volume in (reference, trial)]
        report = spectral_error(reference, trial, 8, native_axes=native)
        self.assertTrue(all(report[key] < target for key, target in LIMITS.items()))
        self.assertGreater(report["reference_stopband_power_over_in_band_power"], 0.0)

    def test_detects_wrong_boundary_phase_and_unfiltered_power(self):
        reference, trial = self.waves()
        shifted = np.roll(trial, 1, axis=0)
        native = [self.axial_coefficients(volume) for volume in (reference, shifted)]
        report = spectral_error(reference, shifted, 8, native_axes=native)
        self.assertGreater(report["native_cutoff_relative_complex_l2"], LIMITS["native_cutoff_relative_complex_l2"])
        self.assertGreater(report["passband_relative_complex_l2"], LIMITS["passband_relative_complex_l2"])
        self.assertEqual(spectral_error(reference, reference, 8)["stopband_power_over_reference_stopband_power"], 1.0)


if __name__ == "__main__":
    unittest.main()
