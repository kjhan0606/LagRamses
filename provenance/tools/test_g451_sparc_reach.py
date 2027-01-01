"""Aperture tests with three-point model curves."""
from dataclasses import replace
import unittest

from g451_sparc import reference_grid
from g451_sparc_reach import coverage
from test_g451_sparc import galaxy


class Reach(unittest.TestCase):
    def test_cut_on_measured_radii(self):
        points = galaxy(radii=(1., 3., 8.)) + galaxy("b", start=3, radii=(1., 3., 8.01))
        rows = coverage(points, {}, reference_grid(points, {}))
        outer = [r for r in rows if r["log_gbar"][0] == -11.]
        self.assertEqual([r["galaxies"] for r in outer], [0, 1, 2, 2, 2])
        self.assertEqual([r["added"] for r in outer], [[], ["a"], ["b"], [], []])

    def test_gap(self):
        points = galaxy(radii=(1., 22., 3.))
        rows = coverage(points, {}, reference_grid(points, {}))
        self.assertFalse(any(r["galaxies"] for r in rows))

    def test_strict_cut(self):
        points = galaxy()
        points[1] = replace(points[1], strict=False)
        self.assertFalse(any(r["galaxies"] for r in coverage(points, {}, reference_grid(points, {}))))

    def test_double_branch(self):
        points = galaxy() + galaxy(start=3, radii=(5., 6., 8.))
        rows = coverage(points, {}, reference_grid(points, {}))
        self.assertEqual(sum(len(r["added"]) for r in rows if r["log_gbar"][0] == -11.), 1)

    def test_guard(self):
        with self.assertRaises(ValueError):
            coverage(galaxy(), {}, {"intervals": []})
