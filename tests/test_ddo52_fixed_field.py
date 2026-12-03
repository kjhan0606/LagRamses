"""Small synthetic geometry and force checks for the prospective DDO 52 comparison."""

from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"provenance/tools"))
from ddo52_fixed_field import KPC_CM, MSUN_G, UNITS_TIME_S, contrast, density_reference, ring_accelerations


class Ddo52FieldTest(unittest.TestCase):
    def test_surface_mass_placement_and_vertical_integral(self):
        # The stellar source occupies the upper-left pixel, gas the lower right.
        source = dict(box_kpc=1., step_kpc=.25, pixels_per_axis=2, unit_length_cm=1.,
                      unit_density_g_cm3=MSUN_G, exponential_heights_kpc=[.1, .05])
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"disc_map_code.dat"
            path.write_text("LAGRAMSES_DISC_MAP_V1\n2 .25\n0 0\n0 3\n2 0\n0 0\n")
            for n in (4, 8):
                rho = density_reference(path, source, n, [2/16, 3/16])
                dx = 1/n
                got = rho.sum(axis=2)*dx
                want = np.zeros((n,n))
                lo, mid, hi = n//4, n//2, 3*n//4
                want[lo:mid,mid:hi] = 2*(-np.expm1(-.5/.1))
                want[mid:hi,lo:mid] = 3*(-np.expm1(-.5/.05))
                np.testing.assert_allclose(got, want, atol=1e-13)
                np.testing.assert_allclose(rho, rho[:,:,::-1])

    def test_signed_midplane_forces_and_curvature(self):
        n = 32
        x = (np.arange(n)+.5)/n - .5
        force = np.zeros((3,n,n,n))
        force[0] = -x[:,None,None] - .5*x[None,:,None]
        force[1] = -x[None,:,None] + .5*x[:,None,None]
        radius = np.array([.1,.2,.3])
        # 1 kpc box, inward force R and positive tangential force 0.5R.
        source = dict(unit_length_cm=KPC_CM)
        unit = KPC_CM/(100*UNITS_TIME_S**2)
        radial, std, tangent = ring_accelerations(force, radius, source)
        np.testing.assert_allclose(radial/unit, radius, rtol=1e-13)
        np.testing.assert_allclose(std/unit, 0, atol=1e-13)
        np.testing.assert_allclose(tangent/unit, radius/2, rtol=1e-13)
        self.assertAlmostEqual(contrast(radius, radial), 0., places=13)
        radial[1] *= 2
        self.assertAlmostEqual(contrast(radius, radial), np.log10(2.), places=13)
        radial[1] = 0.
        self.assertIsNone(contrast(radius, radial))


if __name__ == "__main__":
    unittest.main()
