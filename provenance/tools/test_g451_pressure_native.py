"""Check the conversion of native synthetic gas measurements to signed RAR terms."""
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from g451_pressure import ring_terms
from g451_rar import pair
from test_g451_rar import fixture


class NativePressure(unittest.TestCase):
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
