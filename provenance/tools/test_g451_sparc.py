"""Small synthetic rotation curves with no observational input."""
from dataclasses import replace
import math
import unittest

import numpy as np

from g451_sparc import Point, branches, context, evaluate, samples_for, select, targets, baryons
from ramses_snapshot_units import M_PER_KPC


def galaxy(name="a", offset=0., start=0, radii=(1., 2., 4.)):
    return [Point(name, start+i, r, -10.+offset-.4*i, 10.**(-10.-.5*i),
                  10.**(-9.9-.5*i), True, True) for i, r in enumerate(radii)]


class ObservedBranches(unittest.TestCase):
    def setUp(self):
        self.lo, self.hi = 10.**-10.8, 10.**-10.2
        self.x = targets(self.lo, self.hi)

    def test_signed_acceleration(self):
        self.assertAlmostEqual(baryons(2, -2, 8, -4, .5)*2*M_PER_KPC/1.e6, -4+32-.7*16)

    def test_interpolate_then_compute_residual(self):
        p = galaxy()
        result = context(samples_for(p), self.lo, self.hi)
        obs = np.array([-10.64, -10.40, -10.16])
        np.testing.assert_allclose(result["strict_rows"]["a"]["log_obs"], obs)
        residual = obs - np.array(result["empirical_log_g"])
        np.testing.assert_allclose(result["strict"]["residual_dex"][1], residual)
        self.assertEqual(result["strict_rows"]["a"]["covering_branches"], 1)
        self.assertAlmostEqual(result["strict"]["outer_minus_inner_dex"][1], residual[0]-residual[-1])
        np.testing.assert_allclose(result["paired_ml07_minus_ml05_dex"]["at_samples"][1], -.08)
        self.assertIsNone(evaluate(p, targets(1.e-12, self.hi)))
        with self.assertRaises(ValueError):
            targets(1e-10, 2e-10)

    def test_no_skipped_rows_duplicate_knots_or_invalid_radius(self):
        for change in (dict(index=9), dict(unique=False), dict(radius=1.), dict(radius=21.)):
            p = galaxy()
            p[1] = replace(p[1], **change)
            self.assertEqual(select(branches(p), self.x), {})
        # A flat segment is not allowed. Its neighbour can independently
        # cover the whole interval, so verify the actual accepted indices.
        for bar, indices in ((1.e-10, [1, 2]), (1.e-11, [0, 1])):
            p = galaxy()
            p[1] = replace(p[1], bar=bar)
            self.assertEqual(select(branches(p), self.x)["a"]["source_indices"], indices)
        p = galaxy()
        p[1] = replace(p[1], strict=False)
        r = context(samples_for(p), self.lo, self.hi)
        self.assertEqual(r["strict"]["galaxies"], 0)
        self.assertIsNone(r["strict"]["residual_dex"])
        self.assertEqual(r["inclusive"]["galaxies"], 1)

    def test_no_change_of_galaxies_or_branches_for_paired_ml(self):
        p = galaxy()
        p[1] = replace(p[1], bar_high_ml=p[0].bar_high_ml)
        r = context(samples_for(p+galaxy("b", .3)), self.lo, self.hi)
        self.assertEqual(r["strict"]["galaxies"], 2)
        self.assertEqual(set(r["paired_rows"]), {"b"})
        self.assertEqual(r["common_ml05"]["galaxies"], 1)

    def test_outermost_branch_once_and_common_scaling(self):
        points = galaxy() + galaxy("a", .2, 3, (5., 6., 8.)) + galaxy("b", -.1)
        r = context(samples_for(points), self.lo, self.hi)
        self.assertEqual(r["strict"]["galaxies"], 2)
        self.assertEqual(r["unique_branch"]["galaxies"], 1)
        self.assertEqual(r["strict_rows"]["a"]["source_indices"], [3, 5])
        self.assertEqual(r["strict_rows"]["a"]["covering_branches"], 2)
        shifted = [replace(p, log_obs=p.log_obs+math.log10(1.2)) for p in points]
        later = context(samples_for(shifted), self.lo, self.hi)
        np.testing.assert_allclose(later["strict"]["outer_minus_inner_dex"], r["strict"]["outer_minus_inner_dex"])
        np.testing.assert_allclose(np.array(later["strict"]["residual_dex"])-r["strict"]["residual_dex"],
                                   math.log10(1.2))


if __name__ == "__main__":
    unittest.main()
