"""Shared observed support for the original G451 zooms."""
from dataclasses import replace
import json
from pathlib import Path
import unittest
from unittest.mock import Mock

import numpy as np

from g451_paired_sparc import compare
from g451_sky_rotation import RING_METHOD
from test_g451_equal_acceleration import reports
from test_g451_sparc import galaxy
from test_g451_watch_contrasts import sample


def fixture(**options):
    inputs = sample(**options)
    record, profile, _, _ = inputs
    record.update(pair="51", writers=dict(l="41", q="42"))
    radii = profile["proper_radii_kpc"]
    fields = {m: [np.log10(r["g_bar"]["fine"]) for r in row["rings"]]
              for m, row in profile["models"].items()}
    _, sky = reports(fields["q"], l_gbar=fields["l"], radii=radii)
    sky.update(stage=profile["stage"], radial_method=RING_METHOD)
    for model in sky["models"].values():
        for view in model["views"]:
            for fit, radius in zip(view["rings"], radii, strict=True):
                fit.update(radius_kpc=radius)
    # Both simulated curves span -10.99 to -10.01 after the three mesh cuts.
    # Only b covers the entire interval at the alternate M/L.
    points = galaxy() + [replace(p, bar=p.bar*.8, bar_high_ml=p.bar_high_ml*.8)
                         if p.index == 2 else p for p in galaxy("b", .1)]
    return inputs, sky, points


class OriginalPair(unittest.TestCase):
    def test_disjoint_radii_one_sample_per_galaxy(self):
        inputs, sky, points = fixture()
        read_points = Mock(return_value=(points, {}))
        result = compare(inputs, lambda: sky, read_points)
        read_points.assert_called_once_with()
        self.assertEqual(result["status"], "covered")
        self.assertEqual(result["fixed_radius_status"], "no_common_rotation_interval")
        row, = result["intervals"]
        self.assertEqual(row["segments_proper_kpc"], {"l": [1., 2.], "q": [4., 8.]})
        ref = row["reference"]
        np.testing.assert_allclose(ref["log_gbar"], [-10.99, -10.5, -10.01], atol=2.e-13)
        self.assertEqual(list(ref["strict_rows"]), ["a", "b"])
        self.assertEqual(list(ref["paired_rows"]), ["b"])
        self.assertEqual(ref["common_ml05"]["galaxies"], 1)
        self.assertEqual(ref["common_ml07"]["galaxies"], 1)
        view, = row["views"]
        self.assertEqual(view["inclination_deg"], 60)
        radii = row["fine_radii_proper_kpc"]
        np.testing.assert_allclose(radii["q"], np.multiply(radii["l"], 4))
        for values in view["model_minus_sparc_median"].values():
            delta = np.subtract(values["q"]["fine_dex"], values["l"]["fine_dex"])
            np.testing.assert_allclose(delta, [.2]*3, atol=1.e-12)
        np.testing.assert_allclose(view["q_minus_l_outer_minus_inner_dex"], 0., atol=1.e-12)
        json.dumps(result, allow_nan=False)

    def test_no_galaxy_covers_full_interval(self):
        inputs, sky, points = fixture()
        row, = compare(inputs, lambda: sky, lambda: (points[:2], {}))["intervals"]
        self.assertEqual(row["status"], "no_continuous_observed_branch")
        view, = row["views"]
        self.assertTrue(all(v is None for v in view["model_minus_sparc_median"].values()))
        self.assertAlmostEqual(view["q_minus_l_dex"][1]["fine_median"], .2)

    def test_no_mixing_mass_to_light_samples(self):
        inputs, sky, points = fixture()
        row, = compare(inputs, lambda: sky, lambda: (points[:3], {}))["intervals"]
        offsets = row["views"][0]["model_minus_sparc_median"]
        self.assertIsNotNone(offsets["strict"])
        self.assertIsNone(offsets["common_ml05"])
        self.assertIsNone(offsets["common_ml07"])

    def test_no_replacement_azimuth_or_inclination(self):
        inputs, sky, points = fixture()
        for view in sky["models"]["q"]["views"]:
            view["inclination_deg"] = 45
        with self.assertRaisesRegex(ValueError, "inclination"):
            compare(inputs, lambda: sky, lambda: (points, {}))

    def test_different_angular_origins(self):
        inputs, sky, points = fixture()
        for view in sky["models"]["q"]["views"]:
            view["azimuth_deg"] += 10
        row, = compare(inputs, lambda: sky, lambda: (points, {}))["intervals"]
        angles = row["views"][0]["position_angles_deg"]
        self.assertEqual(angles, {"l": [0, 45], "q": [10, 55]})

    def test_never_extend_or_shrink_intersection(self):
        inputs, sky, points = fixture()
        low = inputs[2]["equal_acceleration"]["outward_low_acceleration"]
        for interval in low["native_intervals"] + low["intervals"]:
            interval["gbar_bounds_m_s2"] = [2.e-11, 3.e-11]
        with self.assertRaisesRegex(ValueError, "different common"):
            compare(inputs, lambda: sky, lambda: (points, {}))

    def test_no_observational_match_without_a_valid_pair(self):
        unread = Mock(side_effect=AssertionError)
        for opts in (dict(projection="failed"), dict(projection="different_inclination"),
                     dict(overlap=False, same_radius=True)):
            inputs, _, _ = fixture(**opts)
            result = compare(inputs, unread, unread)
            self.assertFalse(result["intervals"])
        inputs, _, _ = fixture()
        inputs[3]["models"]["l"]["overdensity_at_stellar_centre"]["fine_cdm_count_bounds"][0] -= 1
        self.assertEqual(compare(inputs, unread, unread)["status"], "insufficient_resolution_or_spin")
        unread.assert_not_called()
