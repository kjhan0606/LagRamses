import unittest
import numpy as np
from ddo133_light import growth, sky_difference


class LightTest(unittest.TestCase):
    def test_area_difference(self):
        def row(a, flux):
            return dict(radius=a, area_restored_mJy=flux, sky_response_mJy_per_MJy_sr=a*a,
                        p3_raw_mJy=flux, p3_corrected_mJy=flux*.9)
        inner, outer = row(2., 10.), row(3., 12.)
        extra = sky_difference(inner, outer, .5)
        self.assertAlmostEqual(extra["high_sky_mJy"], -.5)
        self.assertAlmostEqual(extra["low_sky_mJy"], 4.5)
        self.assertAlmostEqual(extra["zero_in_sky_units"], .8)
        with self.assertRaises(ValueError):
            sky_difference(outer, inner, .5)

    def test_interpolate_flux(self):
        p = {"profile": np.array([[0,0,0,0,15.,16.,100.],[0,0,0,0,14.,15.,200.]])}
        np.testing.assert_allclose(growth(p, 150), np.mean([growth(p, 100), growth(p, 200)], axis=0))
        with self.assertRaises(ValueError):
            growth(p, 201)


if __name__ == "__main__":
    unittest.main()
