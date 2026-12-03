"""Check spacing-dependent reflection operators against a full periodic cube."""

import unittest

import numpy as np

from analyze_qumond_spherical_reference import (
    discrete_phantom_density,
    fourth_order_force,
    periodic_poisson,
)
from ngc2403_fr02_periodic_boxes import DX, FOUR_PI, phantom_rhs, poisson


class PeriodicForceWidthTest(unittest.TestCase):
    def test_two_spacings_agree_with_full_fft_on_the_same_box(self):
        for n in (8, 16):
            with self.subTest(octant_width=n):
                dx = .5 / n
                coordinate = (np.arange(n) + .5) * dx
                density = (1. + .3*np.cos(2*np.pi*coordinate[:, None, None])
                           + .1*np.cos(2*np.pi*coordinate[None, :, None])
                           + .2*np.cos(4*np.pi*coordinate[None, None, :]))
                full = density
                for axis in range(3):
                    full = np.concatenate((full, np.flip(full, axis=axis)), axis=axis)
                expected_phi = periodic_poisson(full, dx)
                expected_phantom = discrete_phantom_density(fourth_order_force(expected_phi, dx), dx, .2)
                observed_phi = poisson(FOUR_PI*density, 1, dx=dx)
                correction = np.zeros_like(density)
                phantom_rhs(observed_phi, .2, correction, dx=dx)
                np.testing.assert_allclose(observed_phi, expected_phi[:n, :n, :n], atol=1e-14, rtol=0.)
                np.testing.assert_allclose(correction / FOUR_PI, expected_phantom[:n, :n, :n],
                                           atol=1e-13, rtol=0.)

    def test_legacy_width_is_preserved(self):
        rhs = np.random.default_rng(9).normal(size=(8, 8, 8))
        np.testing.assert_array_equal(poisson(rhs.copy(), 1), poisson(rhs.copy(), 1, dx=DX))


if __name__ == "__main__":
    unittest.main()
