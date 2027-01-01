"""The two G451 comparisons must be independent, including before the first stars."""
import json
import math
import unittest

from g451_epoch_contrasts import acceleration_coverage, contrasts
from g451_sky_rotation import paired_views
from test_g451_equal_acceleration import reports


def pair(left, right, *, g_l=(-9., -10., -11., -12.), g_q=(-7., -8., -9., -10.)):
    native, sky = reports(g_q, l_gbar=g_l, radii=[1., 2., 4., 8.])
    native.update(stage="z4", aexp=.2, native_streaming_radii_kpc=dict(l=left, q=right),
                  common_streaming_rings=[dict(radius_kpc=r) for r in left if r in right])
    sky.update(stage="z4", radial_method="linear")
    for m, support in native["native_streaming_radii_kpc"].items():
        model = native["models"][m]
        model.update(status="stellar_frame", stars=32)
        for ring in model["rings"]:
            ring.update(vc_relative_kms=abs(ring["vphi_kms"]), source_window="full")
            if ring["radius_kpc"] not in support:
                ring["flags"].append("underresolved")
        for view in sky["models"][m]["views"]:
            for row, radius in zip(view["rings"], sky["radii_kpc"], strict=True):
                row["radius_kpc"] = radius
    return native, sky


class EpochContrasts(unittest.TestCase):
    def test_equal_acceleration_at_disjoint_radii(self):
        result = contrasts(*pair([1., 2.], [4., 8.]))
        self.assertEqual(result["rotation_shape"]["status"], "no_shared_radial_interval")
        rar = result["equal_acceleration"]
        self.assertEqual(rar["status"], "evaluated")
        self.assertEqual(rar["common_projected_inclinations_deg"], [60])
        interval, = rar["comparisons"]
        self.assertEqual(interval["segments_proper_kpc"], dict(l=[1., 2.], q=[4., 8.]))
        json.dumps(result, allow_nan=False)

    def test_common_radii_do_not_guarantee_acceleration_overlap(self):
        result = contrasts(*pair([1., 2.], [1., 2.]))
        self.assertEqual(result["rotation_shape"]["status"], "matched_views")
        self.assertEqual(result["equal_acceleration"]["status"], "no_common_acceleration_interval")

    def test_no_stars_or_no_rotation_emits_no_curves(self):
        native, _ = pair([], [1., 2.])
        for status in ("no_shared_radial_interval", "no_stellar_pair"):
            if status == "no_stellar_pair":
                native["models"]["l"].update(status="no_stars", stars=0, rings=[])
            result = contrasts(native, paired_views({}, native))
            self.assertEqual(result["rotation_shape"]["status"], status)
            self.assertEqual(result["equal_acceleration"]["status"], "no_common_stellar_streaming")

    def test_no_projection_does_not_erase_native_slopes_or_claim_no_overlap(self):
        native, _ = pair([1., 2.], [1., 2.])
        result = contrasts(native, dict(status="failed", diagnostic="projected_rotation.err"))
        self.assertEqual(result["rotation_shape"]["status"], "native_only")
        self.assertEqual(result["equal_acceleration"]["status"], "projection_failed")

    def test_missing_common_inclination_keeps_intrinsic_interval(self):
        native, sky = pair([1., 2.], [4., 8.])
        reference = contrasts(native, sky)["outward_low_acceleration_coverage"]
        view, = reference["projected"]
        self.assertEqual(view["inclination_deg"], 60)
        self.assertEqual(view["bounds_m_s2"], reference["native"]["bounds_m_s2"])
        for view in sky["models"]["q"]["views"]:
            view["inclination_deg"] = 45
        result = contrasts(native, sky)
        coverage = result["outward_low_acceleration_coverage"]
        self.assertEqual(coverage["projected"], [])
        self.assertEqual(coverage["native"], reference["native"])
        self.assertAlmostEqual(coverage["native"]["width_dex"], math.log10(1.2) - .01)
        low = result["equal_acceleration"]["outward_low_acceleration"]
        self.assertFalse(low["intervals"])
        interval, = low["native_intervals"]
        self.assertEqual(interval["segments_proper_kpc"], dict(l=[1., 2.], q=[4., 8.]))

    def test_failed_projection_still_measures_intrinsic_contrast(self):
        native, sky = pair([1., 2.], [4., 8.])
        expected = contrasts(native, sky)
        result = contrasts(native, dict(status="failed", diagnostic="projected_rotation.err"))
        coverage = result["outward_low_acceleration_coverage"]
        self.assertIsNone(coverage["projected"])
        self.assertEqual(coverage["native"], expected["outward_low_acceleration_coverage"]["native"])
        rar = result["equal_acceleration"]
        self.assertEqual(rar["status"], "projection_failed")
        trial, = rar["intrinsic_only"]["comparisons"]
        control, = expected["equal_acceleration"]["comparisons"]
        for a, b in zip(trial["samples"], control["samples"], strict=True):
            self.assertEqual(a["q_minus_l_intrinsic_dex"], b["q_minus_l_intrinsic_dex"])
            self.assertEqual(a["gbar_m_s2"], b["gbar_m_s2"])
            self.assertFalse(a["q_minus_l_projected_dex"])
        json.dumps(result, allow_nan=False)

    def test_width_is_a_union_without_filling_gaps(self):
        spans = [[4.e-12, 1.e-11], [8.e-13, 1.e-12], [2.e-12, 5.e-12],
                 [3.e-12, 4.e-12], [2.e-12, 5.e-12]]
        coverage = acceleration_coverage(dict(gbar_bounds_m_s2=s) for s in spans)
        self.assertEqual(coverage["bounds_m_s2"], [[8.e-13, 1.e-12], [2.e-12, 1.e-11]])
        self.assertAlmostEqual(coverage["width_dex"], math.log10(6.25))

    def test_native_coverage_requires_decline_and_one_source_window(self):
        native, sky = pair([1., 2.], [4., 8.], g_q=(-7., -8., -10., -9.))
        self.assertEqual(contrasts(native, sky)["outward_low_acceleration_coverage"]["native"]["width_dex"], 0)
        native, sky = pair([1., 2.], [4., 8.])
        native["models"]["l"]["rings"][0]["source_window"] = "inner"
        self.assertFalse(contrasts(native, sky)["outward_low_acceleration_coverage"]["native"]["bounds_m_s2"])

    def test_mismatched_stage_or_frame_or_support(self):
        native, sky = pair([1., 2.], [4., 8.])
        with self.assertRaisesRegex(ValueError, "stage"):
            contrasts(native, dict(sky, stage="z9"))
        with self.assertRaisesRegex(ValueError, "support"):
            contrasts(native, dict(sky, status="no_common_stellar_streaming"))
        native["models"]["q"]["stars"] = 0
        with self.assertRaisesRegex(ValueError, "stellar frame"):
            contrasts(native, sky)
