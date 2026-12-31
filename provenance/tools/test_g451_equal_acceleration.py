"""Tests for comparing RAR curves with different baryonic profiles."""
from copy import deepcopy
import unittest

import numpy as np

from g451_equal_acceleration import compare, compare_beams
from ramses_snapshot_units import M_PER_KPC


def reports(q_gbar=(-8.5, -9.5, -10.5)):
    radii = (1., 2., 4.)
    zero = dict(stage="l13-z3", models={}, status="evaluated", radii_kpc=radii)
    native = dict(stage="l13-z3", models={}, proper_radii_kpc=radii,
                  common_streaming_rings=[dict(radius_kpc=r) for r in radii])
    for model, acceleration, delta, sign in (
            ("l", (-9., -10., -11.), .2, 1), ("q", q_gbar, .4, -1)):
        rings = []
        views = []
        speed = sign * np.sqrt(10.**(np.asarray(acceleration) + delta) * np.asarray(radii) * M_PER_KPC) / 1000.
        for r, log_g, v in zip(radii, acceleration, speed, strict=True):
            rings.append(dict(radius_kpc=r, flags=[], vphi_kms=float(v), g_grav=10.**(log_g+delta),
                              g_rot=10.**(log_g+delta-.1),
                              g_bar=dict(base=10.**(log_g-.01), fine=10.**log_g, wide=10.**(log_g+.01))))
        for pa, statuses, factor in (
                (0, ("ok", "ok", "ok"), 1.), (45, ("ok", "no_cool_hydrogen", "ok"), 2.),
                (90, ("ok", "ok", "ok"), -1.)):
            views.append(dict(inclination_deg=60, azimuth_deg=pa,
                              rings=[dict(status=s, projected_kms=float(v*factor))
                                     for s, v in zip(statuses, speed, strict=True)]))
        native["models"][model] = dict(rings=rings)
        zero["models"][model] = dict(views=views)
    return native, zero


class SameAcceleration(unittest.TestCase):
    def test_same_gbar_uses_different_radii_and_coherent_sightlines(self):
        native, projected = reports()
        result = compare(native, projected)
        self.assertEqual(result["status"], "evaluated")
        self.assertEqual(result["fine_overlapping_segment_pairs"], 3)
        self.assertEqual(result["eligible_segments"], dict(l=2, q=2))
        for match in result["comparisons"]:
            for row in match["samples"]:
                self.assertNotEqual(row["radii_proper_kpc"]["l"], row["radii_proper_kpc"]["q"])
                for value in row["q_minus_l_intrinsic_dex"].values():
                    self.assertAlmostEqual(value["fine"], .2)
                    np.testing.assert_allclose(value["source_mesh_range"], [.18, .22], atol=1e-12)
                view, = row["q_minus_l_projected_dex"]
                self.assertEqual(view["usable_sightlines"], dict(l=1, q=1))
                self.assertAlmostEqual(view["fine_median"], .2)

    def test_finite_beam_uses_the_same_baryonic_ranges(self):
        native, reference = reports()
        blurred = deepcopy(reference)
        for view in blurred["models"]["q"]["views"]:
            for ring in view["rings"]:
                ring["projected_kms"] *= .75
        comparison = compare_beams(native, dict(
            stage=reference["stage"], sky_pixel_proper_kpc=.0625,
            series=[dict(reference, beam_fwhm_proper_kpc=0.), dict(blurred, beam_fwhm_proper_kpc=1.)],
        ))
        zero, beam = comparison["beams"]
        self.assertEqual(zero["eligible_segments"], beam["eligible_segments"])
        for a, b in zip(zero["comparisons"], beam["comparisons"], strict=True):
            self.assertEqual(a["gbar_bounds_m_s2"], b["gbar_bounds_m_s2"])
            for before, after in zip(a["samples"], b["samples"], strict=True):
                self.assertEqual(before["q_minus_l_intrinsic_dex"], after["q_minus_l_intrinsic_dex"])
                p0, = before["q_minus_l_projected_dex"]
                p1, = after["q_minus_l_projected_dex"]
                self.assertAlmostEqual(p1["fine_median"] - p0["fine_median"], 2*np.log10(.75))

    def test_a_turning_profile_keeps_both_radial_segments(self):
        result = compare(*reports(q_gbar=(-10.6, -9.1, -10.6)))
        same_inner_l = [row for row in result["comparisons"] if row["segments_proper_kpc"]["l"] == [1., 2.]]
        self.assertEqual([row["segments_proper_kpc"]["q"] for row in same_inner_l], [[1., 2.], [2., 4.]])

    def test_gap_and_unmatched_acceleration_never_extrapolate(self):
        native, projected = reports()
        native["common_streaming_rings"] = [dict(radius_kpc=r) for r in (1., 4.)]
        self.assertEqual(compare(native, projected)["comparisons"], [])
        unrelated = compare(*reports(q_gbar=(-6., -7., -8.)))
        self.assertEqual(unrelated["status"], "no_common_acceleration_interval")
        self.assertEqual(unrelated["comparisons"], [])
        native["common_streaming_rings"] = []
        self.assertEqual(compare(native, projected)["status"], "no_common_stellar_streaming")

    def test_fine_overlap_is_not_enough_for_all_source_grids(self):
        native, projected = reports()
        for row in native["models"]["q"]["rings"]:
            row["g_bar"]["wide"] *= 1e4
        result = compare(native, projected)
        self.assertEqual(result["fine_overlapping_segment_pairs"], 3)
        self.assertEqual(result["comparisons"], [])


if __name__ == "__main__":
    unittest.main()
