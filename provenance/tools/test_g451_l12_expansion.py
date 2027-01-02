"""Synthetic checks of the G451 hierarchy comparison."""
import unittest

import numpy as np

from g451_expansion import check
from g451_l12_expansion import (EPOCH, RADII, SITES, check_positions, compare_sites, contrast,
                                mass_change, mass_comparison)


def pair(gap=.02, reverse=True):
    out = {}
    for model, H in (("q", 12.), ("l", 30.)):
        def local(direction):
            diff = direction*gap if model == "q" else 0.
            return dict(cells=33, mean_over_cosmic=1.02, proper_over_H=1+diff,
                        fundamental_peculiar_over_H=.003, residual_peculiar_over_H=diff-.003)
        sites = {"trace": local(1)}
        for s in SITES:
            for r in RADII:
                sites[f"{s}_{r}"] = local(-1 if reverse and s == "q_parent" else 1)
        out[model] = dict(sites=sites, aexp=EPOCH, cell_kpc=1.7, H_kms_kpc=H)
    return out


class TestHierarchy(unittest.TestCase):
    def test_registration(self):
        cells = np.zeros(2015, dtype=[("parent_id", int), ("intersection", int)])
        cells["parent_id"] = np.arange(len(cells))
        cells["intersection"][:175] = 1
        phase = dict(reference_origin=[110, -98, -56], candidate_origin=[110, -98, -56],
                     identical_cells=256**3)
        shift = [-110, 98, 56]
        check_positions(phase, shift, cells)
        with self.assertRaises(ValueError):
            check_positions(phase, [-110, 98, 55], cells)
        with self.assertRaises(ValueError):
            check_positions(dict(phase, identical_cells=256**3-1), shift, cells)
        cells["parent_id"][1] = 0
        with self.assertRaises(ValueError):
            check_positions(phase, shift, cells)

    def test_resolved_and_box_scale_terms(self):
        old, new = pair(), pair(.03)
        a = new["q"]["sites"]["trace"]
        a["fundamental_peculiar_over_H"] += .015
        a["residual_peculiar_over_H"] -= .015
        row = compare_sites(old, new)[0]["trace"]
        self.assertAlmostEqual(row["D"]["difference"], .01)
        self.assertAlmostEqual(row["fundamental"]["difference"], .015)
        self.assertAlmostEqual(row["remainder"]["difference"], -.005)

    def test_kinematics(self):
        check()

    def test_weight_and_cell_membership(self):
        result = mass_comparison([1, 4, 2], [2, 3, 2], [1, 3, 2], [2, 5, 1])
        self.assertEqual(result["original"]["fractional_change"], 0)
        self.assertEqual(result["original"]["unchanged"], 1)
        self.assertAlmostEqual(result["change_in_fraction"], 1/3)
        self.assertEqual(result["reversed"], 1)
        self.assertEqual(result["both_gained"], 1)
        self.assertEqual(result["both_lost"], 0)

    def test_mass_limits(self):
        for after in ([], [2, 4], [0], [-1], [np.nan]):
            with self.assertRaises(ValueError):
                mass_change([1], after)
        with self.assertRaises(ValueError):
            mass_comparison([1], [2], [1, 2], [1, 3])

    def test_two_hubble_rates(self):
        diff, reversed_order = compare_sites(pair(), pair(.01))
        self.assertAlmostEqual(diff["g451_4"]["D"]["difference"], -.01)
        self.assertAlmostEqual(diff["trace"]["D"]["absolute_difference_over_original"], .5)
        self.assertAlmostEqual(diff["trace"]["proper_rate_kms_kpc"]["common"], 12*1.01-30)
        for r in RADII:
            self.assertTrue(reversed_order[r]["D"])
            self.assertFalse(reversed_order[r]["proper_rate_kms_kpc"])

    def test_ties_and_rank_changes(self):
        for alt in (pair(0), pair(-.02), pair(.02, reverse=False)):
            self.assertFalse(compare_sites(pair(), alt)[1][4]["D"])
        no_gap = contrast(dict(l=1, q=1), dict(l=1, q=2))
        self.assertIsNone(no_gap["absolute_difference_over_original"])
        self.assertFalse(no_gap["same_strict_order"])
        with self.assertRaises(ValueError):
            contrast(dict(l=0, q=np.nan), dict(l=1, q=1))

    def test_mismatched_apertures_and_clocks(self):
        for key, value in (("H_kms_kpc", 18), ("cell_kpc", 1), ("aexp", .012)):
            other = pair()
            other["l"][key] = value
            with self.assertRaises((ValueError, AssertionError)):
                compare_sites(pair(), other)
        other = pair()
        other["q"]["sites"]["q_parent_4"]["cells"] = 34
        with self.assertRaises(ValueError):
            compare_sites(pair(), other)
        other = pair()
        other["q"]["sites"]["g451_4"]["residual_peculiar_over_H"] = .9
        with self.assertRaises(AssertionError):
            compare_sites(pair(), other)


if __name__ == "__main__":
    unittest.main()
