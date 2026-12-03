"""Cross-check the FDM velocity response against direct finite differences."""

from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "provenance/tools"))
from fdm_phase_velocity_response import longitudinal_response, response


class FdmPhaseVelocityResponseTest(unittest.TestCase):
    def test_axis_modes_and_exact_nyquist(self):
        fractions = np.array([.25, .5, .75, 1.])
        q = np.column_stack((np.pi * fractions, np.zeros((len(fractions), 2))))
        along, transverse = longitudinal_response(q)
        np.testing.assert_allclose(along, np.cos(np.pi * fractions / 2)**2, atol=1e-15)
        np.testing.assert_array_equal(transverse, np.zeros(4))
        np.testing.assert_array_equal(response([0., 0., 0.]), np.zeros((3, 3)))
        np.testing.assert_array_equal(response([np.pi, 0., 0.]), np.zeros((3, 3)))

    def test_oblique_fft_mode_against_real_space_stencils(self):
        size = 16
        mode = np.array([3, 5, 1])
        q = 2 * np.pi / size * mode
        positions = np.moveaxis(np.indices((size,) * 3), 0, -1)
        wave = np.cos(positions @ q)
        velocity = wave[..., None] * q / np.linalg.norm(q)
        divergence = sum((np.roll(velocity[..., i], -1, axis=i) - np.roll(velocity[..., i], 1, axis=i)) / 2
                         for i in range(3))
        basis = 2 * np.pi * np.fft.fftfreq(size)
        laplace = -4 * np.sum(np.sin(np.array(np.meshgrid(basis, basis, basis, indexing="ij"))/2)**2, axis=0)
        divergence_hat = np.fft.fftn(divergence)
        potential = np.fft.ifftn(np.divide(divergence_hat, laplace, out=np.zeros_like(divergence_hat),
                                           where=laplace != 0.)).real
        recovered = np.stack([(np.roll(potential, -1, axis=i) - np.roll(potential, 1, axis=i))/2
                              for i in range(3)], axis=-1)
        predicted = response(q) @ (q / np.linalg.norm(q))
        np.testing.assert_allclose(recovered, wave[..., None] * predicted, atol=1e-14)
        _, transverse = longitudinal_response(q)
        self.assertGreater(transverse, 0.)


if __name__ == "__main__":
    unittest.main()
