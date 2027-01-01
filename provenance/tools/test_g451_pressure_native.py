"""Check the conversion of native synthetic gas measurements to signed RAR terms."""
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from g451_pressure import ring_terms
from g451_rar import pair
from test_g451_rar import fixture


class NativePressure(unittest.TestCase):
    def test_cutout_sign_on_native_force_samples(self):
        from g451_equal_acceleration import segments
        from g451_force_ordering import tracks
        import numpy as np

        with TemporaryDirectory() as tmp:
            paths = {m: Path(tmp) / f"{m}.h5" for m in "lq"}
            for m, path in paths.items():
                fixture(path, m == "q")
            radii = [2.4, 4.2, 6.0]
            report = pair(paths, dict(l=1, q=11), radii, link=1., count=2, level=5, size=16, angles=64)
            pair0 = {m: next(segments(report["models"][m]["rings"], radii, set(radii), [])) for m in paths}
            bounds = [-15.8,-15.4]
            samples = [{"l": np.full((1,3),x), "q": np.full((2,3),x+.2)} for x in bounds]
            terms = tracks(pair0,samples,bounds)
            rows = report["models"]["l"]["rings"][:2]
            for j,mesh in enumerate(("base","fine","wide")):
                x = [math.log10(r["g_bar"][mesh]) for r in rows]
                y = [math.log10(r["fixed_source_qumond_acceleration_m_s2"][mesh] /
                                r["fixed_source_newtonian_total_acceleration_m_s2"][mesh]) for r in rows]
                expected = np.interp(bounds,x[::-1],y[::-1])
                np.testing.assert_allclose(terms["fixed_baryon_contrast"][j],expected,atol=1.e-13,rtol=0)
                np.testing.assert_allclose(terms["remainder"][0,0,0,j],.2-expected,atol=1.e-13,rtol=0)

    def test_force_weighting_and_pressure_on_real_reader(self):
        with TemporaryDirectory() as tmp:
            paths = {m: Path(tmp) / f"{m}.h5" for m in "lq"}
            for m, path in paths.items():
                fixture(path, m == "q", pressure_curvature=.25 if m == "l" else 0.)
            report = pair(paths, dict(l=1, q=11), [2.4, 4.2, 6.0], link=1., count=2,
                          level=5, size=16, angles=64)
            for m in "lq":
                first, middle, last = report["models"][m]["rings"]
                for relative in (False, True):
                    for endpoint in (first, last):
                        self.assertNotIn("thermal_pressure", ring_terms(endpoint, relative)["pieces"])
                    term = ring_terms(middle, relative)
                    self.assertEqual("background" in term["pieces"], relative)
                    pressure = term["factor"] * term["pieces"]["thermal_pressure"]
                    if m == "l":
                        self.assertLess(pressure, 0.)
                    else:
                        self.assertAlmostEqual(pressure, 0.)
                    gravity = middle["g_grav_relative_m_s2" if relative else "g_grav"]
                    self.assertAlmostEqual(term["gap"] * term["factor"], math.log10(middle["g_rot"]/gravity))
                    self.assertFalse(term["vertical"])


if __name__ == "__main__":
    unittest.main()
