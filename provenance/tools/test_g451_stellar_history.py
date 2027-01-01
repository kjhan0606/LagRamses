import unittest
import numpy as np

from g451_stellar_history import DTYPE, Epoch, track


def sample(a, groups, target, *, model="l", initial=None, loss=0.):
    rows = []
    for group in groups:
        for ident in group:
            mass = (initial or {}).get(ident, 1.)
            rows.append((ident, min(group), mass, -.35, -.4, mass*(1.-loss)))
    return Epoch(a, model, np.array(sorted(rows), dtype=DTYPE), {min(g): g for g in groups}, target)


class TestContinuity(unittest.TestCase):
    def test_smallest_id_changes_after_mass_loss(self):
        a = sample(.1, [[1, 2, 3, 4], [5, 6]], 1)
        b = sample(.2, [[1], [2, 3, 4, 5, 7, 8], [6]], 2, loss=.4)
        result = track(a, b)
        self.assertEqual(result["status"], "reciprocal")
        self.assertEqual(result["destinations"]["selected_fraction"], .75)
        self.assertEqual(result["origins_of_inherited_stars"]["selected_fraction"], .75)
        self.assertEqual(result["shared_birth_mass_fraction_last"], .5)
        self.assertEqual(result["new_stars"], 2)
        self.assertAlmostEqual(result["new_birth_mass_fraction"], 1./3.)

    def test_same_label_can_mask_a_switch(self):
        a = sample(.1, [[1, 2, 3], [4, 5]], 1)
        b = sample(.2, [[1, 4, 5], [2, 3]], 1)
        record = track(a, b)
        self.assertEqual(record["status"], "different_primary")
        self.assertEqual(record["destinations"]["leaders"], [2])
        self.assertEqual(record["origins_of_inherited_stars"]["leaders"], [4])

    def test_mass_outweighs_count(self):
        a = sample(.1, [[1, 2, 3]], 1, initial={3: 4.})
        b = sample(.2, [[1, 2], [3, 4]], 3, initial={3: 4.})
        self.assertEqual(track(a, b)["status"], "reciprocal")

    def test_split_and_merger_ties(self):
        a = sample(.1, [[1, 2], [3, 4]], 1)
        b = sample(.2, [[1, 3], [2, 4]], 1)
        report = track(a, b)
        self.assertEqual(report["status"], "tied")
        self.assertEqual(report["origins_of_inherited_stars"]["leaders"], [1, 3])
        self.assertEqual(report["destinations"]["leaders"], [1, 2])

    def test_no_frame_is_not_a_zero_change(self):
        a = sample(.1, [], None)
        b = sample(.2, [[1, 2]], 1)
        rec = track(a, b)
        self.assertEqual(rec["status"], "missing_frame")
        self.assertIsNone(rec["destinations"]["selected_fraction"])
        self.assertEqual(rec["new_birth_mass_fraction"], 1.)

    def test_switch_and_birth(self):
        a = sample(.1, [[1, 2], [3, 4]], 1)
        for group, state in [(3, "disjoint"), (5, "only_new_stars")]:
            b = sample(.2, [[1, 2], [3, 4], [5, 6]], group)
            self.assertEqual(track(a, b)["status"], state)

    def test_exhausted_star_is_neither_a_group_nor_a_new_birth(self):
        a = sample(.1, [[1, 2, 3], [4, 5]], 1)
        b = sample(.2, [[1, 2], [3], [4, 5]], 1)
        b.stars["mass"][2] = 0.
        b.stars["label"][2] = 0
        result = track(a, b)
        self.assertEqual(result["exhausted_in_first_selection"], 1)
        self.assertEqual(result["new_stars"], 0)
        self.assertEqual(result["destinations"]["groups"], 1)
        self.assertEqual(result["destinations"]["selected_fraction"], 1.)
        self.assertAlmostEqual(result["shared_birth_mass_fraction_first"], 2./3.)

    def test_bad_history(self):
        a = sample(.1, [[1, 2]], 1)
        for b in (sample(.1, [[1, 2]], 1), sample(.2, [[1, 3]], 1), sample(.2, [[1, 2]], 1, model="q")):
            with self.assertRaises(ValueError):
                track(a, b)
        for key in ("initial", "formed", "proper", "mass"):
            b = sample(.2, [[1, 2]], 1)
            b.stars[key][1] += .001
            with self.assertRaises(ValueError):
                track(a, b)


if __name__ == "__main__":
    unittest.main()
