"""Tests for comparing RAR curves with different baryonic profiles."""
from copy import deepcopy
import unittest

import numpy as np

from g451_equal_acceleration import compare, compare_beams, resolution_contrast
from rar_zoom_matched_rar import G_DAGGER, empirical_log_g
from ramses_snapshot_units import M_PER_KPC


def reports(q_gbar=(-8.5, -9.5, -10.5), *, l_gbar=(-9., -10., -11.), radii=(1., 2., 4.)):
    zero = dict(stage="l13-z3", models={}, status="evaluated", radii_kpc=radii)
    native = dict(stage="l13-z3", models={}, proper_radii_kpc=radii,
                  common_streaming_rings=[dict(radius_kpc=r) for r in radii])
    for model, acceleration, delta, sign in (
            ("l", l_gbar, .2, 1), ("q", q_gbar, .4, -1)):
        rings = []
        views = []
        speed = sign * np.sqrt(10.**(np.asarray(acceleration) + delta) * np.asarray(radii) * M_PER_KPC) / 1000.
        for r, log_g, v in zip(radii, acceleration, speed, strict=True):
            rings.append(dict(radius_kpc=r, flags=[], vphi_kms=float(v), g_grav=10.**(log_g+delta),
                              g_rot=10.**(log_g+delta-.1),
                              g_bar=dict(base=10.**(log_g-.01), fine=10.**log_g, wide=10.**(log_g+.01))))
        valid = ("ok",) * len(radii)
        incomplete = ("ok", "no_cool_hydrogen", *valid[2:])
        for pa, statuses, factor in ((0, valid, 1.), (45, incomplete, 2.), (90, valid, -1.)):
            views.append(dict(inclination_deg=60, azimuth_deg=pa,
                              rings=[dict(status=s, projected_kms=float(v*factor))
                                     for s, v in zip(statuses, speed, strict=True)]))
        native["models"][model] = dict(rings=rings)
        zero["models"][model] = dict(views=views)
    return native, zero


def fixed_sources(native):
    for model, delta in (("l", .32), ("q", .47)):
        for row in native["models"][model]["rings"]:
            row["fixed_source_qumond_acceleration_m_s2"] = {
                mesh: gbar * 10.**delta for mesh, gbar in row["g_bar"].items()
            }


class ResolutionAtEqualAcceleration(unittest.TestCase):
    def setUp(self):
        radii = (0.25, .5, 1., 2., 4., 8., 12., 16.)
        log_gbar = np.linspace(-8., -11.5, len(radii))
        self.profiles = [reports(log_gbar, l_gbar=log_gbar, radii=radii)[0] for _ in range(2)]
        intervals = ([0, 1], [2, 3], [4, 5], [6, 7])
        for index, profile in enumerate(self.profiles):
            profile["aexp"] = .2
            profile["common_streaming_rings"] = []
            profile["native_streaming_radii_kpc"] = {}
            for offset, model in enumerate("lq"):
                indices = intervals[2*index + offset]
                profile["native_streaming_radii_kpc"][model] = [radii[i] for i in indices]
                delta = .2 if model == "l" else (.4 + .15*index)
                for i, log_a in zip(indices, [-9.4 - .05*(2*index + offset), -10.8], strict=True):
                    row = profile["models"][model]["rings"][i]
                    row.update(g_grav=10.**(log_a + delta), g_rot=10.**(log_a + delta - .1),
                               g_bar=dict(base=10.**(log_a-.01), fine=10.**log_a, wide=10.**(log_a+.01)))

    def test_four_profiles_at_the_same_acceleration_can_use_four_different_radii(self):
        result = resolution_contrast(*self.profiles)
        self.assertEqual(result["status"], "evaluated")
        interval, = result["comparisons"]
        self.assertEqual(interval["below_empirical_scale_on_all_outward_branches_m_s2"][1], G_DAGGER)
        for sample in interval["samples"]:
            positions = [r for level in sample["radii_proper_kpc"].values() for r in level.values()]
            self.assertEqual(len(set(positions)), 4)
            for key in ("gravity", "rotation"):
                self.assertAlmostEqual(sample["q_minus_l_intrinsic_dex"]["l12"][key]["fine"], .2)
                self.assertAlmostEqual(sample["q_minus_l_intrinsic_dex"]["l13"][key]["fine"], .35)
                change = sample["l13_minus_l12_dex"][key]
                self.assertAlmostEqual(change["fine"], .15)
                np.testing.assert_allclose(change["source_mesh_range"], [.11, .19], atol=1e-12)

    def test_overlap_must_include_all_reconstructions_at_both_resolutions(self):
        for row in self.profiles[1]["models"]["q"]["rings"]:
            row["g_bar"]["wide"] *= 1.e-3
        result = resolution_contrast(*self.profiles)
        self.assertEqual(result["status"], "no_common_acceleration_interval")
        self.assertFalse(result["comparisons"])

    def test_control_without_resolved_streaming_or_a_matching_epoch(self):
        self.profiles[0]["native_streaming_radii_kpc"]["q"] = []
        self.assertEqual(resolution_contrast(*self.profiles)["status"], "no_common_stellar_streaming")
        self.profiles[0]["aexp"] = .25
        with self.assertRaisesRegex(ValueError, "same expansion factor"):
            resolution_contrast(*self.profiles)


class SameAcceleration(unittest.TestCase):
    def test_projected_speed_must_be_evaluated_at_the_force_radius(self):
        native, projected = reports()
        # Old files have a shared radius vector only.
        self.assertEqual(compare(native, projected)["status"], "evaluated")
        for model in projected["models"].values():
            for view in model["views"]:
                for row, r in zip(view["rings"], projected["radii_kpc"], strict=True):
                    if row["status"] == "ok":
                        row["radius_kpc"] = r
        projected["radial_method"] = "local linear"
        self.assertEqual(compare(native, projected)["status"], "evaluated")
        wrong = projected["models"]["q"]["views"][0]["rings"][1]
        wrong["radius_kpc"] *= 1.2
        with self.assertRaisesRegex(ValueError, "different radii"):
            compare(native, projected)
        del wrong["radius_kpc"]
        with self.assertRaisesRegex(ValueError, "different radii"):
            compare(native, projected)

    def test_beam_metadata_requires_an_explicit_radius_for_every_accepted_fit(self):
        native, projected = reports()
        beams = dict(stage=projected["stage"], radial_method="local linear", sky_pixel_proper_kpc=.0625,
                     series=[dict(projected, beam_fwhm_proper_kpc=0.)])
        with self.assertRaisesRegex(ValueError, "different radii"):
            compare_beams(native, beams)

    def test_relative_gravity_is_compared_at_the_same_baryonic_acceleration(self):
        native, projected = reports()
        for model, correction in (("l", .05), ("q", .08)):
            for ring in native["models"][model]["rings"]:
                ring["g_grav_relative_m_s2"] = ring["g_grav"] * 10.**correction
        result = compare(native, projected)
        for interval in result["comparisons"]:
            for row in interval["samples"]:
                native = row["q_minus_l_intrinsic_dex"]
                self.assertAlmostEqual(native["relative_gravity"]["fine"], .23)
                self.assertAlmostEqual(native["gravity"]["fine"], .2)
                terms = row["q_minus_l_decomposition_dex"]
                self.assertAlmostEqual(terms["relative_gravity_minus_peculiar"]["fine"], .03)
                self.assertAlmostEqual(terms["streaming_minus_relative_gravity"]["fine"], -.03)
                self.assertAlmostEqual(row["q_minus_l_projected_dex"][0]["fine_median"], .2)

    def test_same_gbar_uses_different_radii_and_coherent_sightlines(self):
        native, projected = reports()
        result = compare(native, projected)
        self.assertEqual(result["status"], "evaluated")
        self.assertEqual(result["common_projected_inclinations_deg"], [60])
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

    def test_disjoint_resolved_radii_compare_on_the_low_outward_branch(self):
        native, projected = reports(
            q_gbar=(-8.25, -8.75, -9.25, -11.25), l_gbar=(-9.5, -10.5, -11.5, -12.5),
            radii=(1., 2., 4., 8.))
        native["common_streaming_rings"] = []
        native["native_streaming_radii_kpc"] = dict(l=[1., 2.], q=[4., 8.])
        result = compare(native, projected)
        self.assertEqual(result["status"], "evaluated")
        self.assertEqual(result["eligible_segments"], dict(l=1, q=1))
        match, = result["comparisons"]
        self.assertEqual(match["segments_proper_kpc"], dict(l=[1., 2.], q=[4., 8.]))
        low, = result["outward_low_acceleration"]["intervals"]
        self.assertEqual(low["gbar_bounds_m_s2"][1], G_DAGGER)
        self.assertLess(low["gbar_bounds_m_s2"][0], G_DAGGER)
        self.assertEqual(low["inclinations_deg"], [60])
        self.assertEqual(result["outward_low_acceleration"]["common_projected_inclinations_deg"], [60])

    def test_inner_high_and_rising_low_profiles_keep_the_first_rotation_report(self):
        for left, right in (
                ((-8., -8.5, -9.), (-8.1, -8.6, -9.1)),
                ((-11., -10., -9.), (-10.9, -9.9, -8.9))):
            with self.subTest(left=left):
                report = compare(*reports(q_gbar=right, l_gbar=left))
                self.assertEqual(report["common_projected_inclinations_deg"], [60])
                self.assertFalse(report["outward_low_acceleration"]["intervals"])
                self.assertFalse(report["outward_low_acceleration"]["common_projected_inclinations_deg"])

    def test_low_overlap_requires_a_common_projected_inclination(self):
        native, projected = reports()
        for view in projected["models"]["q"]["views"]:
            view["inclination_deg"] = 75
        result = compare(native, projected)
        self.assertTrue(result["comparisons"])
        self.assertFalse(result["outward_low_acceleration"]["intervals"])
        self.assertFalse(result["outward_low_acceleration"]["common_projected_inclinations_deg"])

    def test_fixed_source_and_streaming_terms_recover_the_projected_difference(self):
        native, projected = reports()
        fixed_sources(native)
        for row in native["models"]["q"]["rings"]:
            row["g_rot"] = row["g_grav"] * 10.**(-.3)
        result = compare(native, projected)
        self.assertEqual(result["status"], "evaluated")
        for segment_pair in result["comparisons"]:
            for sample in segment_pair["samples"]:
                terms = sample["q_minus_l_decomposition_dex"]
                source = terms["fixed_source_gravity"]
                fixed = source["fine"]
                self.assertEqual(source["available_mesh_pairs"], 9)
                self.assertAlmostEqual(fixed["fixed_lcdm_baryons"], .12)
                self.assertAlmostEqual(fixed["different_realized_baryons"], .15)
                self.assertAlmostEqual(fixed["native_qumond_minus_fixed_source"], -.07)
                # Reconstruct each fixed-source force at its own mesh's matching radius.
                np.testing.assert_allclose(source["source_mesh_ranges"]["different_realized_baryons"],
                                           [.15, .15], atol=1e-12)
                stream = terms["streaming_minus_gravity"]["fine"]
                self.assertAlmostEqual(stream, -.2)
                view, = sample["q_minus_l_projected_dex"]
                projection = view["projection_minus_streaming"]["fine_median"]
                self.assertAlmostEqual(projection, .2)
                self.assertAlmostEqual(sum(fixed.values()) + stream + projection, view["fine_median"])
                gbar = sample["gbar_m_s2"]
                self.assertAlmostEqual(sample["empirical_g_m_s2"] / 10.**empirical_log_g(gbar), 1.)
                empirical_residual = sample["intrinsic_residual_from_empirical_dex"]["l"]["gravity"]["fine"]
                self.assertAlmostEqual(empirical_residual, np.log10(gbar) + .2 - empirical_log_g(gbar))
                los_residual = view["residual_from_empirical_dex"]
                self.assertAlmostEqual(los_residual["q"]["fine_median"] - los_residual["l"]["fine_median"],
                                       view["fine_median"])

    def test_law_response_uses_the_combined_sink_and_baryon_force(self):
        native, sky = reports()
        fixed_sources(native)
        for m, shift in (("q", .09), ("l", .03)):
            for row in native["models"][m]["rings"]:
                row["fixed_source_newtonian_baryon_acceleration_m_s2"] = {
                    k: v * 10.**shift for k, v in row["g_bar"].items()}
        for match in compare(native, sky)["comparisons"]:
            for sample in match["samples"]:
                source = sample["q_minus_l_decomposition_dex"]["fixed_source_gravity"]
                result = source["law_by_source"]
                self.assertEqual(result["available_mesh_pairs"], 9)
                fine = result["fine"]
                self.assertAlmostEqual(fine["boost_on_l"], .29)
                self.assertAlmostEqual(fine["boost_on_q"], .38)
                self.assertAlmostEqual(fine["source_shift_newtonian"], .06)
                self.assertAlmostEqual(fine["source_shift_qumond"], .15)
                self.assertAlmostEqual(fine["boost_difference"],
                                       fine["source_shift_qumond"] - fine["source_shift_newtonian"])
                np.testing.assert_allclose(result["source_mesh_ranges"]["boost_difference"],
                                           [.09, .09], atol=1.e-12)

    def test_scalar_law_on_different_radial_grids_has_zero_excess(self):
        native, sky = reports()
        for model in native["models"].values():
            for row in model["rings"]:
                row["fixed_source_newtonian_baryon_acceleration_m_s2"] = row["g_bar"].copy()
                row["fixed_source_qumond_acceleration_m_s2"] = {
                    k: 10.**empirical_log_g(v) for k, v in row["g_bar"].items()}
        offsets = []
        for match in compare(native, sky)["comparisons"]:
            for sample in match["samples"]:
                source = sample["q_minus_l_decomposition_dex"]["fixed_source_gravity"]
                result = source["law_by_source"]
                offsets.append(abs(result["fine"]["boost_difference"]))
                self.assertAlmostEqual(result["fine"]["source_shift_newtonian"], 0.)
                np.testing.assert_allclose(result["source_mesh_ranges"]["excess_over_empirical"],
                                           [0., 0.], atol=1.e-12)
        self.assertGreater(max(offsets), 1.e-3)

    def test_local_simple_nu_is_distinct_from_the_empirical_curve(self):
        native, sky = reports()
        for model in native["models"].values():
            for row in model["rings"]:
                row["fixed_source_newtonian_baryon_acceleration_m_s2"] = row["g_bar"].copy()
                row["fixed_source_qumond_acceleration_m_s2"] = {
                    k: .5*(g + np.sqrt(g*g + 4.*1.2e-10*g)) for k, g in row["g_bar"].items()}
        empirical_offsets = []
        for match in compare(native, sky)["comparisons"]:
            for sample in match["samples"]:
                source = sample["q_minus_l_decomposition_dex"]["fixed_source_gravity"]
                result = source["law_by_source"]
                empirical_offsets.append(abs(result["fine"]["excess_over_empirical"]))
                np.testing.assert_allclose(result["source_mesh_ranges"]["excess_over_simple_nu"],
                                           [0., 0.], atol=1.e-12)
        self.assertGreater(max(empirical_offsets), 1.e-4)

    def test_lcdm_cutout_steps_at_equal_baryonic_acceleration(self):
        native, projected = reports()
        fixed_sources(native)
        for row in native["models"]["l"]["rings"]:
            for kind, offset in (("newtonian_total", .30), ("newtonian_baryon", .03)):
                row[f"fixed_source_{kind}_acceleration_m_s2"] = {
                    mesh: gbar*10.**offset for mesh, gbar in row["g_bar"].items()
                }
        result = compare(native, projected)
        for match in result["comparisons"]:
            for sample in match["samples"]:
                source = sample["q_minus_l_decomposition_dex"]["fixed_source_gravity"]
                path = source["lcdm_cutout_path"]
                self.assertEqual(path["available_meshes"], 3)
                self.assertAlmostEqual(path["fine"]["native_to_cutout_newtonian"], .10)
                self.assertAlmostEqual(path["fine"]["remove_cdm"], -.27)
                self.assertAlmostEqual(path["fine"]["switch_baryons_to_qumond"], .29)
                self.assertAlmostEqual(sum(path["fine"].values()), source["fine"]["fixed_lcdm_baryons"])

    def test_non_inward_cutout_does_not_remove_the_rar_measurement(self):
        native, projected = reports()
        fixed_sources(native)
        for row in native["models"]["l"]["rings"]:
            row["fixed_source_newtonian_baryon_acceleration_m_s2"] = row["g_bar"].copy()
            row["fixed_source_newtonian_total_acceleration_m_s2"] = {
                mesh: (2*gbar if mesh != "fine" else -gbar) for mesh, gbar in row["g_bar"].items()
            }
        result = compare(native, projected)
        self.assertEqual(result["status"], "evaluated")
        for match in result["comparisons"]:
            for sample in match["samples"]:
                source = sample["q_minus_l_decomposition_dex"]["fixed_source_gravity"]
                self.assertIsNotNone(source["fine"])
                self.assertIsNone(source["lcdm_cutout_path"]["fine"])
                self.assertEqual(source["lcdm_cutout_path"]["available_meshes"], 2)

    def test_missing_fixed_source_keeps_the_native_rotation_and_projection(self):
        native, projected = reports()
        fixed_sources(native)
        native["models"]["q"]["rings"][1]["fixed_source_qumond_acceleration_m_s2"]["fine"] = None
        result = compare(native, projected)
        self.assertEqual(result["status"], "evaluated")
        for match in result["comparisons"]:
            for sample in match["samples"]:
                source = sample["q_minus_l_decomposition_dex"]["fixed_source_gravity"]
                self.assertIsNone(source["fine"])
                self.assertEqual(source["available_mesh_pairs"], 6)
                self.assertAlmostEqual(sample["q_minus_l_intrinsic_dex"]["gravity"]["fine"], .2)
                self.assertAlmostEqual(sample["q_minus_l_projected_dex"][0]["fine_median"], .2)

    def test_finite_beam_uses_the_same_baryonic_ranges(self):
        native, reference = reports()
        fixed_sources(native)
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
                self.assertEqual(before["q_minus_l_decomposition_dex"], after["q_minus_l_decomposition_dex"])
                self.assertAlmostEqual(p1["projection_minus_streaming"]["fine_median"] -
                                       p0["projection_minus_streaming"]["fine_median"], 2*np.log10(.75))

    def test_beam_response_separates_image_and_selection_effects(self):
        native, direct = reports()
        # Two valid azimuths in Q. The faster one drops out at finite beam.
        second = direct["models"]["q"]["views"][1]
        for row in second["rings"]:
            row["status"] = "ok"
        pixel = deepcopy(direct)
        for view in pixel["models"]["q"]["views"]:
            for row in view["rings"]:
                row["projected_kms"] *= 1.1
        smooth = deepcopy(pixel)
        smooth["models"]["q"]["views"].reverse()
        for view in smooth["models"]["q"]["views"]:
            for row in view["rings"]:
                if view["azimuth_deg"] == 45:
                    row["status"] = "unresolved_native_projection"
                row["projected_kms"] *= .8
        series = [dict(pixel, beam_fwhm_proper_kpc=0.), dict(smooth, beam_fwhm_proper_kpc=1.)]
        beams = dict(stage=direct["stage"], sky_pixel_proper_kpc=.0625, series=series)
        result = compare_beams(native, beams, direct)
        self.assertEqual(result["reference"], "direct_projection")
        for pair in result["beams"][1]["comparisons"]:
            for sample in pair["samples"]:
                view, = sample["q_minus_l_projected_dex"]
                response = view["angular_response_fine_dex"]
                self.assertEqual(response["matched_azimuths_deg"], {"l": [0], "q": [0]})
                self.assertAlmostEqual(response["pixelization_dex"], 2*np.log10(1.1))
                self.assertAlmostEqual(response["gaussian_smoothing_dex"], 2*np.log10(.8))
                self.assertAlmostEqual(response["sightline_selection_dex"], -np.log10(2.))
                self.assertAlmostEqual(response["total_change_dex"], 2*np.log10(.88)-np.log10(2.))

    def test_disjoint_beam_azimuths_do_not_give_a_smoothing_estimate(self):
        native, direct = reports()
        smooth = deepcopy(direct)
        smooth["models"]["l"]["views"][0]["azimuth_deg"] = 180
        beams = dict(stage=direct["stage"], sky_pixel_proper_kpc=.0625, series=[
            dict(direct, beam_fwhm_proper_kpc=0.), dict(smooth, beam_fwhm_proper_kpc=.5)])
        zero, beam = compare_beams(native, beams, direct)["beams"]
        sample = beam["comparisons"][0]["samples"][0]
        response = sample["q_minus_l_projected_dex"][0]["angular_response_fine_dex"]
        self.assertEqual(response["status"], "no_shared_azimuth")
        self.assertNotIn("gaussian_smoothing_dex", response)
        beams["series"] = beams["series"][1:]
        with self.assertRaisesRegex(ValueError, "unsmoothed raster"):
            compare_beams(native, beams, direct)

    def test_reports_line_of_sight_quality_only_for_accepted_velocity_tracks(self):
        native, projected = reports()
        for model, value in (("l", 2.), ("q", 4.)):
            for view in projected["models"][model]["views"]:
                for ring in view["rings"]:
                    ring["los_fit_residual_rms_kms"] = value if view["azimuth_deg"] == 0 else 99.
        result = compare(native, projected)
        for match in result["comparisons"]:
            for sample in match["samples"]:
                view, = sample["q_minus_l_projected_dex"]
                for model, value in (("l", 2.), ("q", 4.)):
                    stats = view["los_velocity_diagnostics_fine_mesh"][model]
                    self.assertEqual(stats["los_fit_residual_rms_kms"],
                                     dict(median=value, range=[value, value], sightlines=1))
                    self.assertNotIn("los_bulk_dispersion_rms_kms", stats)

    def test_a_turning_profile_keeps_both_radial_segments(self):
        result = compare(*reports(q_gbar=(-10.6, -9.1, -10.6)))
        same_inner_l = [row for row in result["comparisons"] if row["segments_proper_kpc"]["l"] == [1., 2.]]
        self.assertEqual([row["segments_proper_kpc"]["q"] for row in same_inner_l], [[1., 2.], [2., 4.]])

    def test_a_change_of_source_window_ends_a_segment(self):
        native, projected = reports()
        for row, window in zip(native["models"]["l"]["rings"], ("inner", "full", "full"), strict=True):
            row["source_window"] = window
        result = compare(native, projected)
        self.assertEqual(result["eligible_segments"]["l"], 1)
        self.assertTrue(result["comparisons"])
        self.assertTrue(all(row["segments_proper_kpc"]["l"] == [2., 4.] for row in result["comparisons"]))

    def test_gap_and_unmatched_acceleration_never_extrapolate(self):
        native, projected = reports()
        native["common_streaming_rings"] = [dict(radius_kpc=r) for r in (1., 4.)]
        self.assertEqual(compare(native, projected)["comparisons"], [])
        unrelated = compare(*reports(q_gbar=(-6., -7., -8.)))
        self.assertEqual(unrelated["status"], "no_common_acceleration_interval")
        self.assertEqual(unrelated["comparisons"], [])
        self.assertEqual(unrelated["common_projected_inclinations_deg"], [])
        native["common_streaming_rings"] = []
        self.assertEqual(compare(native, projected)["status"], "no_common_stellar_streaming")

    def test_native_overlap_can_lack_a_common_projected_inclination(self):
        native, projected = reports()
        for view in projected["models"]["q"]["views"]:
            view["inclination_deg"] = 45
        result = compare(native, projected)
        self.assertEqual(result["status"], "evaluated")
        self.assertTrue(result["comparisons"])
        self.assertEqual(result["common_projected_inclinations_deg"], [])

    def test_fine_overlap_is_not_enough_for_all_source_grids(self):
        native, projected = reports()
        for row in native["models"]["q"]["rings"]:
            row["g_bar"]["wide"] *= 1e4
        result = compare(native, projected)
        self.assertEqual(result["fine_overlapping_segment_pairs"], 3)
        self.assertEqual(result["comparisons"], [])


if __name__ == "__main__":
    unittest.main()
