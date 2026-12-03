"""Check the shared phantom force of a plane wave near equal sector densities."""

from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "provenance/tools"))
from analyze_qumond_spherical_reference import FOURPI, discrete_reference
from verify_bimond_two_sector import A0_CODE, WAVE_CASES, wave_density_difference, wave_metrics


class SmallAmplitudeBimondTest(unittest.TestCase):
    def test_shared_force_scales_as_square_root_and_generates_third_harmonic(self):
        cells = 64
        phase = 2 * np.pi * (np.arange(cells) + .5) / cells
        wave = np.sin(phase)
        cosine = np.cos(phase)
        a0 = 1.
        amplitudes = []

        # Equal background densities and opposite single-mode perturbations
        # give zero Newtonian sum. The BIMOND common force equals the
        # QUMOND-minus-Newtonian reference evaluated on the density difference.
        for amplitude in (0., 1e-6, 4e-6):
            density_difference = -amplitude * (2 * np.pi / FOURPI) * cosine
            cube = np.broadcast_to(density_difference[:, None, None], (cells,) * 3)
            differential_force, boosted_force = discrete_reference(cube, 1 / cells, a0)
            common_force = boosted_force[0, :, 0, 0] - differential_force[0, :, 0, 0]
            if amplitude == 0.:
                np.testing.assert_array_equal(common_force, np.zeros(cells))
                continue

            expected = np.sqrt(a0 * amplitude) * np.sign(wave) * np.sqrt(abs(wave))
            np.testing.assert_allclose(
                2 / cells * np.dot(common_force, wave),
                2 / cells * np.dot(expected, wave),
                rtol=.003,
            )
            fundamental = 2 / cells * np.dot(common_force, wave)
            third_harmonic = 2 / cells * np.dot(common_force, np.sin(3 * phase))
            self.assertAlmostEqual(third_harmonic / fundamental, 1 / 7, delta=.002)
            amplitudes.append(fundamental)
        self.assertAlmostEqual(amplitudes[1] / amplitudes[0], 2., delta=.003)

    def test_imposed_field_linearizes_the_shared_force_anisotropically(self):
        cells = 64
        phase = 2 * np.pi * (np.arange(cells) + .5) / cells
        wave = np.sin(phase)
        a0 = 1.
        # Test a fixed external differential acceleration of magnitude a0.
        nu_minus_one = (np.sqrt(5.) - 1) / 2
        y_nu_prime = -1 / np.sqrt(5.)
        for angle in (0., np.pi / 4, np.pi / 2):
            with self.subTest(angle=angle):
                external = a0 * np.array([np.cos(angle), np.sin(angle), 0.])
                response = nu_minus_one + y_nu_prime * np.cos(angle)**2
                fundamentals = []
                for amplitude in (1e-4, 4e-4):
                    density = -amplitude * (2 * np.pi / FOURPI) * np.cos(phase)
                    cube = np.broadcast_to(density[:, None, None], (cells,) * 3)
                    differential, boosted = discrete_reference(
                        cube, 1 / cells, a0, external_newtonian=external,
                    )
                    shared = boosted - differential
                    np.testing.assert_array_equal(shared[1:], 0.)
                    common_fundamental = 2 / cells * np.dot(shared[0, :, 0, 0], wave)
                    relative_fundamental = 2 / cells * np.dot(differential[0, :, 0, 0], wave)
                    self.assertAlmostEqual(common_fundamental / relative_fundamental, response, delta=.002)
                    fundamentals.append(common_fundamental)
                self.assertAlmostEqual(fundamentals[1] / fundamentals[0], 4., delta=1e-5)

        _, uniform_response = discrete_reference(
            np.zeros((8,) * 3), 1 / 8, a0, external_newtonian=[0., a0, 0.],
        )
        np.testing.assert_array_equal(uniform_response, 0.)

    def test_native_metric_contract_with_reference_sector_fields(self):
        cells = 64
        x = (np.arange(cells) + .5) / cells
        for amplitude in WAVE_CASES.values():
            density = wave_density_difference(x, amplitude)
            cube = np.broadcast_to(density[:, None, None], (cells,) * 3)
            ordinary, twin = 1e-3 + .5 * cube, 1e-3 - .5 * cube
            difference, boosted = discrete_reference(ordinary - twin, 1 / cells, A0_CODE)
            shared = boosted - difference
            report = wave_metrics((ordinary, twin), (shared + .5 * difference, shared - .5 * difference),
                                  amplitude)
            if amplitude:
                self.assertAlmostEqual(report["relative_fundamental_code"] / (amplitude * A0_CODE),
                                       1., delta=.002)
                with self.assertRaises(AssertionError):
                    wave_metrics((twin, ordinary), (shared - .5 * difference, shared + .5 * difference),
                                 amplitude)
            else:
                self.assertEqual(report["common_fundamental_code"], 0.)


if __name__ == "__main__":
    unittest.main()
