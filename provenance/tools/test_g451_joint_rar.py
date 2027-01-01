"""Synthetic checks of the paired G451 acceleration and particle intervals."""
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from g451_equal_acceleration import compare, resolution_contrast
from g451_joint_rar import LEVELS, digest, joint_intervals, profile_statistics, run, stellar_spin, verify_native
from g451_pressure import ring_terms
from ramses_snapshot_units import M_PER_KPC
from g451_sparc import match_joint
from test_g451_sparc import galaxy
import test_g451_radial_purity as radial
from test_g451_equal_acceleration import reports
from zoom_stellar_groups import measure as stellar_catalogue


def fixture():
    profiles, projections, counts = {}, {}, {}
    # Four different declining segments, with no common physical radius.
    radii = (.25, .5, 1., 2., 4., 8., 12., 16., 20.87)
    for level, offset in zip(LEVELS, (0, 5), strict=True):
        indices = {"l": offset, "q": offset+2}
        tracks = {m: [-10.-.5*(i-j) for i in range(len(radii))] for m, j in indices.items()}
        native, sky = reports(tracks["q"], l_gbar=tracks["l"], radii=radii)
        native["stage"] = sky["stage"] = level+"-z3"
        native["aexp"] = .25
        native["common_streaming_rings"] = []
        native["native_streaming_radii_kpc"] = {m: radii[j:j+2] for m, j in indices.items()}
        counts[level] = {}
        for model in indices:
            for view in sky["models"][model]["views"]:
                for radius, row in zip(radii, view["rings"], strict=True):
                    row["radius_kpc"] = radius
            counts[level][model] = dict(apertures=[
                dict(radius_kpc=r, fine_cdm_count=100 if model=="l" else 0, coarse_cdm_count=0,
                     coarse_cdm_fraction=0. if model=="l" else None, stellar_count=12) for r in radii])
            # Keep one orientation by default.
            sky["models"][model]["views"] = sky["models"][model]["views"][:1]
        profiles[level] = native
        projections[level] = sky
    resolution = dict(profiles=profiles, status="no_common_resolved_stellar_radii",
                      equal_acceleration=resolution_contrast(profiles["l12"], profiles["l13"]),
                      stellar_centre_matches={m: dict(status="matched") for m in "lq"})
    return resolution, projections, counts


def rasters(sky):
    return {k: dict(stage=row["stage"], status="evaluated", sky_pixel_proper_kpc=.0625,
                    series=[dict(deepcopy(row), beam_fwhm_proper_kpc=w) for w in (0., .5, 1.)])
            for k, row in sky.items()}


class JointProjectedComparison(unittest.TestCase):
    def force_fixture(self, offset):
        resolution, sky, counts = fixture()
        for profile in resolution["profiles"].values():
            for ring in profile["models"]["l"]["rings"]:
                for name, boost in (("newtonian_total",.3),("newtonian_baryon",0.),("qumond",.3+offset)):
                    ring["fixed_source_"+name+"_acceleration_m_s2"] = {
                        mesh:gbar*10.**boost for mesh,gbar in ring["g_bar"].items()}
        return resolution, sky, counts

    def ordering(self, args):
        interval, = joint_intervals(*args)["intervals"]
        return interval["force_ordering"]

    def beam_result(self, args, beams):
        interval, = joint_intervals(*args, beams=beams)["intervals"]
        return interval["beam_ordering"]

    def test_beam_contrast_survives_opposing_fitted_speed_errors(self):
        args = self.force_fixture(.4)
        beams = rasters(args[1])
        baseline = self.beam_result(args, beams)["matched_velocity_precision"]
        self.assertEqual(baseline["tracks"], 2*4*3*3)
        floor = baseline["q_above_l"]
        # A 0.2 dex difference can shrink by 0.01 dex on each source mesh.
        self.assertAlmostEqual(floor["best"]["minimum_gap_dex"], .18)
        f = floor["whole_interval_limit"]
        self.assertAlmostEqual(2*np.log10((1+f)/(1-f)), .18)
        self.assertIsNotNone(floor["open_interval_at_test_error_m_s2"])
        self.assertIsNone(baseline["q_below_l"]["best"])
        self.assertIsNone(baseline["shape"])
        for row in beams["l12"]["series"][-1]["models"]["q"]["views"][0]["rings"]:
            row["projected_kms"] *= .95
        result = self.beam_result(args, beams)["matched_velocity_precision"]
        self.assertAlmostEqual(result["q_above_l"]["best"]["minimum_gap_dex"], .18 + 2*np.log10(.95))
        self.assertIsNone(result["q_above_l"]["open_interval_at_test_error_m_s2"])
        self.assertIsNone(result["shape"])

    def test_projected_error_limit_does_not_require_counterfactual_force(self):
        args = fixture()
        beams = rasters(args[1])
        report = self.beam_result(args, beams)
        self.assertEqual(report["status"], "incomplete_fixed_source_forces")
        self.assertIsNotNone(report["matched_velocity_precision"]["q_above_l"]["best"])
        args[2]["l12"]["l"]["apertures"][1]["coarse_cdm_count"] = 1
        self.assertNotIn("matched_velocity_precision", self.beam_result(args, beams))

    def test_best_gap_inside_an_interval_and_strict_tie(self):
        from g451_force_ordering import velocity_precision
        gaps = np.array([[-.05, .95], [.55, -.45]])
        for sign, key in ((1, "q_above_l"), (-1, "q_below_l")):
            result = velocity_precision([(sign*gaps, np.ones(2))], [-11., -10.])
            line = result[key]
            self.assertIsNone(line["whole_interval_limit"])
            self.assertAlmostEqual(np.log10(line["best"]["gbar_m_s2"]), -10.7)
            self.assertAlmostEqual(line["best"]["minimum_gap_dex"], .25)
            lo, hi = np.log10(line["open_interval_at_test_error_m_s2"])
            self.assertAlmostEqual(lo, -10.95 + result["equivalent_gap_dex"])
            self.assertAlmostEqual(hi, -10.45 - result["equivalent_gap_dex"])
        tie = np.full((1, 2), 2*np.log10(1.1/.9))
        exact = velocity_precision([(tie, np.ones(1))], [-11., -10.])
        self.assertAlmostEqual(exact["q_above_l"]["whole_interval_limit"], .1)
        self.assertIsNone(exact["q_above_l"]["open_interval_at_test_error_m_s2"])
        self.assertIsNone(velocity_precision([(gaps-.25, np.ones(2))], [-11., -10.])["q_above_l"]["best"])

    def test_gap_envelope_matches_all_pairwise_intersections(self):
        from g451_force_ordering import largest_common_gap
        from itertools import combinations
        rng = np.random.default_rng(451)
        for size in (1, 2, 8, 35):
            for _ in range(10):
                lines = rng.normal(size=(size, 2))
                points = [0., 1.]
                for a, b in combinations(lines, 2):
                    left, right = a - b
                    if left * right < 0:
                        points.append(left/(left-right))
                actual, gap = largest_common_gap(lines)
                value = lambda x: min((1-x)*lines[:, 0] + x*lines[:, 1])
                self.assertTrue(0 <= actual <= 1)
                self.assertAlmostEqual(gap, value(actual), places=11)
                self.assertAlmostEqual(gap, max(map(value, points)), places=11)

    def test_shape_bound_uses_native_velocity_errors_once(self):
        from g451_force_ordering import velocity_precision, velocity_tracks
        from itertools import product
        from types import SimpleNamespace
        # The common interval uses half of the Q segment and a quarter of L.
        pair = {"q": SimpleNamespace(weights=lambda x: np.full(3, .1 + (-10.-x)*.5)),
                "l": SimpleNamespace(weights=lambda x: np.full(3, .3 + (-10.-x)*.25))}
        endpoints = [{"q": np.full((2, 3), offset), "l": np.zeros((3, 3))} for offset in (.15, 0.)]
        gaps, spans = velocity_tracks(pair, endpoints, [-11., -10.])
        self.assertEqual(gaps.shape, (54, 2))
        np.testing.assert_allclose(spans, .75)
        shape = velocity_precision([(gaps, spans)], [-11., -10.])["shape"]
        self.assertTrue(shape["survives_test_error"])
        # A constant multiplicative velocity offset changes only the normalization.
        self.assertEqual(shape["direction"], "q_minus_l_larger_outside")
        new = velocity_precision([(gaps-2.3, spans)], [-11., -10.])["shape"]
        self.assertAlmostEqual(new["limiting_fractional_speed_error"], shape["limiting_fractional_speed_error"])
        f = shape["limiting_fractional_speed_error"]
        changes = []
        for shifts in product((-f, f), repeat=4):
            q_in, q_out, l_in, l_out = 2*np.log10(1+np.array(shifts))
            changes.append(.15 + .5*(q_out-q_in) - .25*(l_out-l_in))
        self.assertAlmostEqual(min(changes), 0.)
        # The smallest absolute change need not set the tightest bound.
        more = velocity_precision([(gaps, spans), (np.array([[.18, 0.]]), np.array([1.8]))], [-11., -10.])
        self.assertFalse(more["shape"]["survives_test_error"])
        self.assertAlmostEqual(more["shape"]["limiting_fractional_speed_error"], np.tanh(.1*np.log(10.)/4))

    def test_invalid_or_reversing_speed_tracks(self):
        from g451_force_ordering import velocity_precision
        for lines, width in (([[np.nan, 1.]], [1.]), ([[1., 0.]], [0.]), ([[1., 0.]], [2.1])):
            with self.assertRaisesRegex(ValueError, "Invalid projected velocity"):
                velocity_precision([(np.array(lines), np.array(width))], [-11., -10.])
        lines = np.array([[.12, .07], [-.12, -.07]])
        result = velocity_precision([(lines, np.ones(2))], [-11., -10.])
        self.assertIsNone(result["shape"])
        self.assertTrue(all(result[k]["best"] is None for k in ("q_above_l", "q_below_l")))

    def test_beam_reversal_at_one_resolution_rules_out_joint_sign(self):
        args = self.force_fixture(.4)
        beams = rasters(args[1])
        before = self.beam_result(args, beams)
        full = before["full_support_open_intervals_gbar_m_s2"]
        self.assertEqual(full, self.ordering(args)["open_intervals_gbar_m_s2"])
        self.assertIsNotNone(full["q_above_l"]["reverses_after_subtraction"])
        for r in beams["l12"]["series"][-1]["models"]["q"]["views"][0]["rings"]:
            r["projected_kms"] *= .5
        after = self.beam_result(args, beams)
        self.assertIsNotNone(after["by_projection_m_s2"]["direct"]["q_above_l"]["projected"])
        self.assertIsNone(after["full_support_open_intervals_gbar_m_s2"]["q_above_l"]["projected"])
        self.assertEqual(joint_intervals(*args, beams=beams)["status"], "matched_support")
        json.dumps(after, allow_nan=False)

    def test_beam_intersection_needs_the_same_sightlines(self):
        args = self.force_fixture(.4)
        views = args[1]["l13"]["models"]["q"]["views"]
        views.append(dict(deepcopy(views[0]), azimuth_deg=45))
        beams = rasters(args[1])
        series = beams["l13"]["series"]
        series[2]["models"]["q"]["views"][0]["rings"][7]["status"] = "unbracketed_radius"
        selection = self.beam_result(args, beams)
        self.assertEqual(selection["azimuths_deg"][60]["l13"]["q"], [45])
        self.assertFalse(selection["full_direct_coverage"])
        self.assertIsNone(selection["full_support_open_intervals_gbar_m_s2"])
        self.assertIsNotNone(selection["matched_open_intervals_gbar_m_s2"]["q_above_l"]["projected"])
        series[1]["models"]["q"]["views"][1]["rings"][8]["projected_kms"] *= -1
        self.assertEqual(self.beam_result(args, beams)["status"], "no_common_beam_sightlines")

    def test_beam_sign_intersection_inside_the_segment(self):
        args = self.force_fixture(.4)
        beams = rasters(args[1])
        # Endpoint contrasts for the two beams vary oppositely with log gbar.
        for sky, desired in zip(beams["l13"]["series"][1:], ((-.1, .4), (.4, -.1)), strict=True):
            view = sky["models"]["q"]["views"][0]
            for i, offset in zip((8, 7), desired, strict=True):
                view["rings"][i]["projected_kms"] *= 10.**((offset - .2)/2.)
        report = self.beam_result(args, beams)
        span = report["full_support_open_intervals_gbar_m_s2"]["q_above_l"]["projected"]
        # The three source grids offset log gbar by up to 0.01 dex.
        # For slopes +1 and -1 the Q track moves by 0.02 and 0 dex,
        # respectively. The LCDM track can move by 0.01 dex in both cases.
        np.testing.assert_allclose(np.log10(span), [-10.4 + .03, -10.1 - .01], atol=1.e-10, rtol=0.)

    def test_reject_mismatched_beam_scale_and_contamination(self):
        args = self.force_fixture(.4)
        beams = rasters(args[1])
        beams["l12"]["sky_pixel_proper_kpc"] *= 2
        with self.assertRaisesRegex(ValueError, "sky pixel"):
            self.beam_result(args, beams)
        beams = rasters(args[1])
        beams["l12"]["series"][1]["beam_fwhm_proper_kpc"] = .8
        with self.assertRaisesRegex(ValueError, "beam series"):
            self.beam_result(args, beams)
        args[2]["l13"]["l"]["apertures"][6]["coarse_cdm_count"] = 1
        self.assertEqual(self.beam_result(args, rasters(args[1]))["status"], "coarse_cdm_inside_outer_radius")

    def source_fixture(self):
        args = self.force_fixture(.1)
        for profile in args[0]["profiles"].values():
            for ring in profile["models"]["q"]["rings"]:
                ring["fixed_source_newtonian_baryon_acceleration_m_s2"] = ring["g_bar"].copy()
                ring["fixed_source_qumond_acceleration_m_s2"] = {
                    mesh: g * 10.**(.4 + np.log10(g) + 10.25) for mesh, g in ring["g_bar"].items()}
        return args

    def test_intrinsic_boost_changes_sign_without_a_shared_view(self):
        args = self.source_fixture()
        args[1]["l12"]["models"]["q"]["views"][0]["inclination_deg"] = 45
        result = joint_intervals(*args)
        self.assertEqual(result["status"], "no_shared_projected_inclination")
        response = result["intervals"][0]["source_dependence"]
        self.assertEqual(response["mesh_pairs_across_levels"], 18)
        boost = response["boost_difference"]
        np.testing.assert_allclose(np.log10(boost["q_below_l_open_gbar_m_s2"]), [-10.49, -10.25])
        np.testing.assert_allclose(np.log10(boost["q_above_l_open_gbar_m_s2"]), [-10.25, -10.01])
        for level in LEVELS:
            np.testing.assert_allclose(boost["fine_endpoints_dex"][level], [-.24, .24], atol=1.e-12)
        json.dumps(response, allow_nan=False)

    def test_off_diagonal_mesh_pair_can_reverse_the_boost_contrast(self):
        args = self.source_fixture()
        for level, profile in args[0]["profiles"].items():
            for model in ("l", "q"):
                for ring in profile["models"][model]["rings"]:
                    ring["fixed_source_qumond_acceleration_m_s2"] = {
                        mesh: g * 10.**(.3 + .1*(model == "q") + .2*(mesh == "wide" and level == "l13"))
                        for mesh, g in ring["g_bar"].items()}
        estimate = joint_intervals(*args)["intervals"][0]["source_dependence"]["boost_difference"]
        np.testing.assert_allclose(estimate["range_dex"], [-.1, .3], atol=1.e-12)
        self.assertIsNone(estimate["q_above_l_open_gbar_m_s2"])
        self.assertIsNone(estimate["q_below_l_open_gbar_m_s2"])

    def test_outward_force_and_coarse_cdm_preclude_a_source_claim(self):
        args = self.source_fixture()
        ring = args[0]["profiles"]["l13"]["models"]["q"]["rings"][7]
        ring["fixed_source_newtonian_baryon_acceleration_m_s2"]["wide"] = -1.e-10
        interval = joint_intervals(*args)["intervals"][0]
        self.assertEqual(interval["source_dependence"]["status"], "incomplete_fixed_source_forces")
        self.assertEqual(interval["force_ordering"]["status"], "evaluated")
        args[2]["l12"]["l"]["apertures"][1]["coarse_cdm_count"] = 1
        result = joint_intervals(*args)["intervals"][0]["source_dependence"]
        self.assertEqual(result, dict(status="coarse_cdm_inside_outer_radius"))

    def test_fixed_baryons_reverse_or_preserve_ordering(self):
        for fixed, expected in ((.4,"reverses_after_subtraction"),(.05,"persists_after_subtraction")):
            out = self.ordering(self.force_fixture(fixed))
            json.dumps(out,allow_nan=False)
            self.assertEqual(out["tracks"],18)
            span = out["open_intervals_gbar_m_s2"]
            self.assertIsNone(span["q_below_l"]["projected"])
            for key in ("projected",expected):
                np.testing.assert_allclose(np.log10(span["q_above_l"][key]),[-10.49,-10.01])
            for case in out["by_inclination_and_level"]:
                terms = case["components"]
                for key,value in (("fixed_baryon_contrast",fixed),("remove_cdm",-.3),
                                  ("change_force_on_baryons",.3+fixed),("remainder",.2-fixed)):
                    np.testing.assert_allclose(terms[key]["fine_endpoint_pair_median_dex"],value)

    def test_shared_mesh_cancels_correlated_error(self):
        args = self.force_fixture(.188)
        for p in args[0]["profiles"].values():
            for ring in p["models"]["l"]["rings"]:
                for mesh,step in zip(("base","fine","wide"),(-.01,0.,.01),strict=True):
                    ring["fixed_source_qumond_acceleration_m_s2"][mesh] *= 10.**step
        result = self.ordering(args)
        for case in result["by_inclination_and_level"]:
            terms = case["components"]
            # Subtracting endpoints of independent ranges would give -0.018.
            np.testing.assert_allclose(terms["remainder"]["range_dex"],[.002,.022])
        self.assertIsNotNone(result["open_intervals_gbar_m_s2"]["q_above_l"]["persists_after_subtraction"])

    def test_both_resolutions_and_all_views_required(self):
        args = self.force_fixture(.4)
        for ring in args[0]["profiles"]["l12"]["models"]["l"]["rings"]:
            ring["fixed_source_qumond_acceleration_m_s2"] = ring["fixed_source_newtonian_total_acceleration_m_s2"]
        span = self.ordering(args)["open_intervals_gbar_m_s2"]["q_above_l"]
        self.assertIsNotNone(span["projected"])
        self.assertIsNone(span["persists_after_subtraction"])
        self.assertIsNone(span["reverses_after_subtraction"])
        for sky in args[1].values():
            for model in ("l","q"):
                views = sky["models"][model]["views"]
                extra = deepcopy(views[0])
                extra["inclination_deg"] = 45
                if model=="l":
                    for ring in extra["rings"]:
                        ring["projected_kms"] *= 2
                views.append(extra)
        outcome = self.ordering(args)
        self.assertEqual(outcome["tracks"],36)
        for side in outcome["open_intervals_gbar_m_s2"].values():
            self.assertIsNone(side["projected"])

    def test_sign_intersection_between_samples(self):
        from g451_force_ordering import simultaneous_sign
        # Neither endpoint nor the midpoint shows the common positive sign.
        lines = [[-.1,.9],[.3,-.7]]
        np.testing.assert_allclose(np.log10(simultaneous_sign(lines,1,[-11.,-10.])),[-10.9,-10.7])
        self.assertIsNone(simultaneous_sign(lines,-1,[-11.,-10.]))
        self.assertIsNone(simultaneous_sign([[1.e-14,1.e-14]],1,[-11.,-10.]))

    def test_no_claim_with_coarse_particles_or_missing_force(self):
        args = self.force_fixture(.4)
        args[2]["l12"]["l"]["apertures"][1]["coarse_cdm_count"]=1
        self.assertEqual(self.ordering(args)["status"],"coarse_cdm_inside_outer_radius")
        args = self.force_fixture(.4)
        ring = args[0]["profiles"]["l12"]["models"]["l"]["rings"][1]
        ring["fixed_source_qumond_acceleration_m_s2"]["wide"]=-1.e-10
        self.assertEqual(self.ordering(args)["status"],"incomplete_fixed_source_forces")

    def test_use_each_azimuth_and_source_mesh_at_both_endpoints(self):
        # First let the two rows switch order. Then shift all tracks by
        # the same amount to detect any mixing of endpoint extrema.
        tracks = [np.array([[.1, .2, .3], [.5, .6, .7]]),
                  np.full((2, 3), .5),
                  np.array([[1., .9, .8], [.6, .5, .4]])]
        report = profile_statistics(tracks, np.zeros(3))
        np.testing.assert_allclose(report["outer_minus_inner_range_dex"], [-.9, .3])
        self.assertAlmostEqual(report["outer_minus_inner_fine_median_dex"], -.3)
        tracks[2] = tracks[0] + .07
        report = profile_statistics(tracks, np.zeros(3))
        np.testing.assert_allclose(report["outer_minus_inner_range_dex"], [-.07, -.07])

    def test_projected_vs_local_from_the_same_four_curves(self):
        joint = dict(joint_intervals(*fixture()), epoch="z3", aexp=.25)
        report = match_joint(joint, galaxy(), {"a": "synthetic"})
        json.dumps(report, allow_nan=False)
        interval, = report["intervals"]
        self.assertTrue(report["local_context_only"])
        self.assertEqual(interval["status"], "covered")
        x = np.array(interval["reference"]["log_gbar"])
        np.testing.assert_allclose(x, [-10.49, -10.25, -10.01])
        local = .8*(x+10.) - 10.
        view, = interval["views"]
        for level in LEVELS:
            result = view["model_minus_local_median"][level]
            for m, offset in (("l", .2), ("q", .4)):
                expected = x+offset-local
                np.testing.assert_allclose(result[m]["fine_dex"], expected, atol=1.e-12)
                self.assertAlmostEqual(result[m]["outer_minus_inner_fine_dex"], expected[0]-expected[2])
        empty = match_joint(joint, [], {})["intervals"][0]
        self.assertEqual(empty["status"], "no_continuous_observed_branch")
        self.assertFalse(empty["views"])
        joint["intervals"][0]["views"][0]["samples"][0]["gbar_m_s2"] *= 1.01
        with self.assertRaisesRegex(ValueError, "Different simulation"):
            match_joint(joint, galaxy(), {})

    def test_no_observational_ranking_for_contaminated_or_missing_pairs(self):
        args = fixture()
        args[2]["l12"]["l"]["apertures"][1]["coarse_cdm_count"] = 1
        joint = dict(joint_intervals(*args), epoch="z3", aexp=.25)
        self.assertEqual(match_joint(joint, galaxy(), {})["intervals"], [])
        joint = dict(joint_intervals(*fixture()), epoch="z3", aexp=.25)
        joint["intervals"][0]["outer_apertures"]["l13"]["l"]["coarse_cdm_count"] = 1
        with self.assertRaisesRegex(ValueError, "Coarse CDM"):
            match_joint(joint, galaxy(), {})

    def test_disjoint_radii_and_pointwise_contrast(self):
        args = fixture()
        result = joint_intervals(*args)
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["status"], "matched_support")
        interval, = result["intervals"]
        self.assertEqual(interval["outer_apertures"]["l13"]["q"]["radius_kpc"], 20.87)
        view, = interval["views"]
        self.assertEqual(view["direction"], "q_above_l")
        # Each model contributes ±0.01 dex. The two levels span the same range.
        np.testing.assert_allclose(view["joint_range_dex"], [.18, .22], atol=1.e-11)
        for sample in view["samples"]:
            for level in LEVELS:
                self.assertAlmostEqual(sample["q_minus_l_dex"][level]["fine_median"], .2)
            self.assertAlmostEqual(sample["l13_minus_l12_fine_dex"], 0.)
            np.testing.assert_allclose(sample["l13_minus_l12_range_dex"], [-.04, .04], atol=1.e-11)

    def test_projected_contrast_closes_with_opposite_gravity_and_streaming_terms(self):
        resolution, projections, counts = fixture()
        for level in LEVELS:
            for model in "lq":
                rings = resolution["profiles"][level]["models"][model]["rings"]
                for row in rings:
                    x = np.log10(row["g_bar"]["fine"])
                    correction = .05 if model == "l" else -.35 + .5*(x+10.)
                    row["g_grav_relative_m_s2"] = row["g_grav"] * 10.**correction
            q_views = projections[level]["models"]["q"]["views"]
            extra = deepcopy(q_views[0])
            extra["azimuth_deg"] = 90
            for native, sky in zip(resolution["profiles"][level]["models"]["q"]["rings"],
                                   extra["rings"], strict=True):
                x = np.log10(native["g_bar"]["fine"])
                sky["projected_kms"] *= 10.**((.12 + .4*(x+10.))/2)
            q_views.append(extra)

        interval, = joint_intervals(resolution, projections, counts)["intervals"]
        self.assertEqual(interval["gravity_frame"], "proper_relative")
        view, = interval["views"]
        x = np.log10([row["gbar_m_s2"] for row in view["samples"]])
        expected = dict(gravity_minus_empirical=-.2 + .5*(x+10.),
                        projection_minus_streaming=.06 + .2*(x+10.))
        expected["streaming_minus_gravity"] = .2 - expected["gravity_minus_empirical"]
        for level in LEVELS:
            terms = view["dynamical_residuals"][level]
            for name, values in expected.items():
                contrast = terms[name]["q_minus_l"]
                np.testing.assert_allclose(contrast["fine_median_dex"], values, atol=1.e-12)
                self.assertAlmostEqual(contrast["outer_minus_inner_fine_median_dex"], values[0] - values[-1])
            observed = [row["q_minus_l_dex"][level]["fine_median"] for row in view["samples"]]
            np.testing.assert_allclose(observed, sum(expected.values()), atol=1.e-12)
            self.assertTrue(np.all(np.asarray(observed) > 0))
            self.assertTrue(np.all(expected["gravity_minus_empirical"] < 0))

        del resolution["profiles"]["l12"]["models"]["q"]["rings"][3]["g_grav_relative_m_s2"]
        fallback, = joint_intervals(resolution, projections, counts)["intervals"]
        self.assertEqual(fallback["gravity_frame"], "peculiar")
        for level in LEVELS:
            gravity = fallback["views"][0]["dynamical_residuals"][level]["gravity_minus_empirical"]
            np.testing.assert_allclose(gravity["q_minus_l"]["fine_median_dex"], .2, atol=1.e-12)

    def momentum_fixture(self):
        resolution, sky, counts = fixture()
        for level in LEVELS:
            for model, contrast in (("l", .1), ("q", .3)):
                for row in resolution["profiles"][level]["models"][model]["rings"]:
                    r = row["radius_kpc"]
                    v2 = row["vphi_kms"]**2
                    row["g_rot"] = v2 * 1.e6 / (r * M_PER_KPC)
                    row["g_grav"] = row["g_rot"] * (1. + contrast)
                    row["g_grav_relative_m_s2"] = row["g_grav"] + .05 * row["g_rot"]
                    pressure = contrast * v2
                    row["radial_momentum"] = dict(
                        radial_velocity_frame="peculiar", streaming_v2_km2_s2=v2,
                        density_weighted_gravity_v2_km2_s2=v2 * (1.02 + contrast),
                        azimuthal_variance_km2_s2=.04*v2, thermal_support_km2_s2=pressure,
                        radial_momentum_flux_km2_s2=-.03*v2, gravity_minus_midplane_terms_km2_s2=.01*v2,
                        radial_stencil=dict(disjoint_rings=True, overlaps_centre_cell=False,
                                            radii_kpc=[r/2, r, 2*r]),
                        vertical_samples=[dict(half_height_proper_kpc=h, azimuths=64,
                                               azimuths_with_three_distinct_leaves=64, overlaps_centre_cell=False,
                                               vertical_flux_term_km2_s2=h*.02*v2) for h in (.25, .5)])
        return resolution, sky, counts

    def test_signed_pressure_terms_close_at_both_resolutions(self):
        interval, = joint_intervals(*self.momentum_fixture())["intervals"]
        momentum = interval["radial_momentum"]
        self.assertEqual(momentum["common_heights_kpc"], [.25, .5])
        self.assertTrue(momentum["common_radial_derivative"])
        for item in momentum["comparisons"]:
            for level in LEVELS:
                terms = item["terms_dex"][level]
                native = interval["views"][0]["dynamical_residuals"][level]["streaming_minus_gravity"]
                for label in ("l", "q", "q_minus_l"):
                    total = np.sum([term[label+"_fine"] for term in terms.values()], axis=0)
                    np.testing.assert_allclose(total, native[label]["fine_median_dex"], atol=1.e-12)
                self.assertTrue(np.all(np.array(terms["radial_flux"]["q_fine"]) > 0))
                self.assertTrue(np.all(np.array(terms["thermal_pressure"]["q_minus_l_fine"]) < 0))
                np.testing.assert_allclose(terms["thermal_pressure"]["q_fine"], -.3*np.log10(1.35)/.35)
                self.assertIn("background", terms)
        json.dumps(momentum, allow_nan=False)

    def test_mixed_derivative_coverage_is_not_zero_support(self):
        args = self.momentum_fixture()
        row = args[0]["profiles"]["l13"]["models"]["q"]["rings"][-1]
        budget = row["radial_momentum"]
        budget["radial_stencil"] = None
        budget["vertical_samples"][0]["azimuths_with_three_distinct_leaves"] = 63
        del row["g_grav_relative_m_s2"]
        interval, = joint_intervals(*args)["intervals"]
        result = interval["radial_momentum"]
        self.assertEqual(result["common_heights_kpc"], [.5])
        self.assertFalse(result["common_radial_derivative"])
        for terms in result["comparisons"][0]["terms_dex"].values():
            self.assertFalse({"thermal_pressure", "radial_flux", "background"} & terms.keys())
            self.assertIn("vertical_flux", terms)
        budget["vertical_samples"][1]["vertical_flux_term_km2_s2"] = None
        case, = joint_intervals(*args)["intervals"][0]["radial_momentum"]["comparisons"]
        self.assertIsNone(case["half_height_proper_kpc"])
        self.assertNotIn("vertical_flux", case["terms_dex"]["l13"])
        del row["radial_momentum"]
        status = joint_intervals(*args)["intervals"][0]["radial_momentum"]["status"]
        self.assertEqual(status, "missing_native_momentum")

    def test_equal_speed_and_invalid_momentum(self):
        args = self.momentum_fixture()
        row = args[0]["profiles"]["l12"]["models"]["l"]["rings"][0]
        row["g_grav"] = row["g_rot"]
        terms = ring_terms(row, False)
        self.assertAlmostEqual(terms["factor"] * row["vphi_kms"]**2, -1/np.log(10.))
        row["radial_momentum"]["thermal_support_km2_s2"] *= 2
        with self.assertRaisesRegex(ValueError, "do not close"):
            joint_intervals(*args)

    def test_contamination_only_in_outer_shell(self):
        resolution, projections, counts = fixture()
        counts["l13"]["l"]["apertures"][6].update(coarse_cdm_count=1, coarse_cdm_fraction=.03)
        result = joint_intervals(resolution, projections, counts)
        self.assertEqual(result["status"], "coarse_cdm_inside_outer_radius")
        self.assertEqual(result["projected_intervals_without_enclosed_coarse_cdm"], 0)
        self.assertEqual(result["intervals"][0]["outer_apertures"]["l13"]["l"]["radius_kpc"], 12.)

    def test_opposite_sense_can_erase_a_projected_difference(self):
        for level in LEVELS:
            for model, factor in (("l", -2.), ("q", -.5)):
                args = fixture()
                rows = args[1][level]["models"][model]["views"]
                extra = deepcopy(rows[0])
                extra["azimuth_deg"] = 45
                for ring in extra["rings"]:
                    ring["projected_kms"] *= factor
                rows.append(extra)
                report = joint_intervals(*args)
                json.dumps(report, allow_nan=False)
                interval, = report["intervals"]
                view, = interval["views"]
                test, = interval["rotation_sense_test"]
                self.assertEqual(view["direction"], "q_above_l")
                self.assertEqual(view["azimuths_deg"][level][model], [0])
                self.assertEqual(test["aligned_range_dex"], view["joint_range_dex"])
                self.assertEqual(test["azimuths_deg"][level][model]["opposite"], [45])
                self.assertEqual(test["either_sense_direction"], "includes_zero")
                self.assertAlmostEqual(test["either_sense_range_dex"][0], .18-2*np.log10(2))
                self.assertAlmostEqual(test["either_sense_range_dex"][1], .22)

    def test_opposite_sense_does_not_create_primary_support(self):
        args = fixture()
        for ring in args[1]["l13"]["models"]["q"]["views"][0]["rings"]:
            ring["projected_kms"] *= -1
        report = joint_intervals(*args)
        self.assertEqual(report["status"], "no_shared_projected_inclination")
        interval, = report["intervals"]
        self.assertFalse(interval["views"])
        test, = interval["rotation_sense_test"]
        self.assertIsNone(test["aligned_direction"])
        self.assertEqual(test["either_sense_direction"], "q_above_l")

    def test_no_interpolation_across_zero_missing_or_changing_sense(self):
        args = fixture()
        views = args[1]["l13"]["models"]["q"]["views"]
        for angle in (45, 90):
            views.append(dict(deepcopy(views[0]), azimuth_deg=angle))
        views[0]["rings"][7]["projected_kms"] = 0.
        views[1]["rings"][8]["projected_kms"] *= -1
        views[2]["rings"][7] = dict(status="unbracketed_radius")
        interval, = joint_intervals(*args)["intervals"]
        test, = interval["rotation_sense_test"]
        self.assertEqual(test["azimuths_deg"]["l13"]["q"], dict(
            zero=[0], sign_change=[45], unresolved=[90], aligned=[], opposite=[]))
        self.assertIsNone(test["either_sense_range_dex"])
        self.assertIsNone(test["either_sense_direction"])

    def test_inclination_cannot_be_filled_from_another_view(self):
        args = fixture()
        args[1]["l12"]["models"]["l"]["views"][0]["inclination_deg"] = 45
        interval, = joint_intervals(*args)["intervals"]
        tests = interval["rotation_sense_test"]
        self.assertEqual([v["inclination_deg"] for v in tests], [45, 60])
        self.assertTrue(all(v["either_sense_direction"] is None for v in tests))

    def test_projection_needs_one_common_inclination(self):
        args = fixture()
        args[1]["l12"]["models"]["q"]["views"][0]["inclination_deg"] = 45
        self.assertEqual(joint_intervals(*args)["status"], "no_shared_projected_inclination")

    def test_no_direct_extrapolation_or_broken_annulus(self):
        resolution, projections, counts = fixture()
        for index in (7, 8):
            skew = deepcopy(projections)
            skew["l13"]["models"]["q"]["views"][0]["rings"][index]["status"] = "unbracketed_radius"
            self.assertEqual(joint_intervals(resolution, skew, counts)["status"], "no_shared_projected_inclination")
        pair = resolution["equal_acceleration"]["comparisons"][0]
        pair["below_empirical_scale_on_all_outward_branches_m_s2"][0] *= .98
        with self.assertRaisesRegex(ValueError, "four source-grid"):
            joint_intervals(resolution, projections, counts)

    def test_change_of_sign_is_visible_across_angles_or_resolutions(self):
        for level in LEVELS:
            args = fixture()
            views = args[1][level]["models"]["q"]["views"]
            extra = deepcopy(views[0])
            extra["azimuth_deg"] = 90
            for ring in extra["rings"]:
                ring["projected_kms"] *= .6
            views.append(extra)
            view, = joint_intervals(*args)["intervals"][0]["views"]
            self.assertEqual(view["direction"], "includes_zero")
            self.assertEqual(view["azimuths_deg"][level]["q"], [0, 90])

    def test_no_cross_identity_or_high_acceleration_claim(self):
        resolution, _, _ = fixture()
        resolution["equal_acceleration"]["comparisons"][0]["below_empirical_scale_on_all_outward_branches_m_s2"] = None
        self.assertEqual(joint_intervals(resolution, {}, {})["status"], "no_four_way_low_acceleration_interval")
        resolution["stellar_centre_matches"]["q"]["status"] = "different_nearest_centre"
        self.assertEqual(joint_intervals(resolution, {}, {})["status"], "unverified_stellar_match")

    def test_modified_output_is_rejected(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            run = base/"runs"/"fixture"
            path = run/"output_00003"/"data_00003.h5"
            path.parent.mkdir(parents=True)
            path.write_text("tiny test file")
            (run/"COMPLETE").touch()
            (run/"artifacts.sha256").touch()
            (run/"checkpoint.sha256").write_text(f"{digest(path)}  output_00003/data_00003.h5\n")
            hashes = {name: digest(run/name) for name in ("checkpoint.sha256", "artifacts.sha256")}
            self.assertEqual(verify_native(path, hashes, base).st_size, len("tiny test file"))
            (run/"checkpoint.sha256").write_text("different\n")
            with self.assertRaisesRegex(ValueError, "manifest changed"):
                verify_native(path, hashes, base)

    def test_legacy_two_star_frame_preserves_full_measurement(self):
        from g451_joint_rar import compare_stellar_spin
        from g451_l13_resume_guard import continuation_reason
        resolution, sky, counts = fixture()
        result = joint_intervals(resolution, sky, counts)
        self.assertEqual(result["status"], "matched_support")
        intervals = deepcopy(result["intervals"])
        paths = {k: dict(l=None, q=None) for k in LEVELS}
        for level, profile in resolution["profiles"].items():
            for model, row in profile["models"].items():
                two = (level, model) == ("l13", "q")
                omissions = (dict(defined_axes=1, undefined_axes=1, maximum_axis_change_deg=180.)
                             if two else dict(defined_axes=3, undefined_axes=0, maximum_axis_change_deg=3.))
                row["group"] = dict(first_star_id=13, stars=2 if two else 3, stellar_mass_msun=2.,
                                    kinematics=dict(spin_axis=[0., 0., 1.], effective_stellar_count=2.,
                                                    leave_one_out_spin=omissions))
        result["stellar_spin"] = compare_stellar_spin(paths, resolution["profiles"])
        measured = result["stellar_spin"]["frames"]["l13"]["q"]
        self.assertEqual(measured["leave_one_out_spin"]["undefined_axes"], 2)
        self.assertEqual(result["stellar_spin"]["single_star_dependent_frames"], [["l13", "q"]])
        self.assertEqual(continuation_reason(result), "stellar_axis_depends_on_one_star")
        self.assertEqual(result["intervals"], intervals)
        self.assertEqual(result["status"], "matched_support")

    def test_joint_reader_on_four_small_native_particle_tables(self):
        resolution, sky, _ = fixture()
        with TemporaryDirectory() as directory:
            base = Path(directory).resolve()
            pair = base/"analysis/g451_l13_z3_pair_101"
            high = base/"analysis/g451_l13_z3_projected_102"
            comparison = base/"analysis/g451_ic_resolution_compare-z3_103"
            for d in (pair, high, comparison):
                d.mkdir(parents=True)
            models = {m: dict(manifest_digests=[]) for m in "lq"}
            record = dict(status="ready", epoch="z3", pair_job="101", projected_job="102",
                          comparison_job="103", snapshots={k: {} for k in LEVELS})
            for k in LEVELS:
                for model in "lq":
                    writer = base/"runs"/f"{k}_{model}"
                    path = writer/"output_00002/data_00002.h5"
                    path.parent.mkdir(parents=True)
                    helper = radial.TestRadialPurity()
                    helper.path = path
                    axis = (0., 1., 0.) if (k, model) == ("l12", "q") else (0., 0., 1.)
                    census = helper.fixture(model, int(k[1:]), spin_axis=axis)
                    # Preserve the 64 kpc proper test box at a=0.25.
                    with h5py.File(path, "r+") as f:
                        f["header"].attrs.update(dict(aexp=.25, boxlen_ini=.256))
                    row = resolution["profiles"][k]["models"][model]
                    row.update(census["models"][model])
                    group, = stellar_catalogue(path, 1., 2, kinematics=True)["groups"]
                    if (k, model) != ("l12", "q"):
                        # The active native profiles predate the spin diagnostics.
                        group["kinematics"].pop("effective_stellar_count")
                        group["kinematics"].pop("leave_one_out_spin")
                    selected = dict(group, g451_gas_aperture=dict(half_width_proper_kpc=1., mass_fraction=.75))
                    row.update(group=group, selected=selected, stellar_centres=[selected], status="stellar_frame")
                    models[model][k] = dict(box_kpc=64.)
                    for ring in row["rings"]:
                        ring["vc_relative_kms"] = abs(ring["vphi_kms"])
                        if ring["radius_kpc"] not in resolution["profiles"][k]["native_streaming_radii_kpc"][model]:
                            ring["flags"] = ["unresolved"]
                    for ring in row["rings"]:
                        ring["source_window"] = "full"
                    record["snapshots"][k][model] = str(path)
                    (writer/"COMPLETE").touch()
                    (writer/"artifacts.sha256").write_text("test")
                    (writer/"checkpoint.sha256").write_text(f"{digest(path)}  output_00002/data_00002.h5\n")
                    models[model]["manifest_digests"].append(
                        {name: digest(writer/name) for name in ("artifacts.sha256", "checkpoint.sha256")})
            high_native = resolution["profiles"]["l13"]
            (pair/"stellar_rar.json").write_text(json.dumps(high_native))
            (pair/"rotation_review.json").write_text(json.dumps(dict(
                lcdm_resolution=dict(meets_target=True, target=1000000, count_bounds=[1000000, 1000000]))))
            (high/"equal_acceleration.json").write_text(json.dumps(compare(high_native, sky["l13"])))
            (high/"projected_rotation.json").write_text(json.dumps(sky["l13"]))
            (comparison/"comparison.json").write_text(json.dumps(dict(
                models=models, aexp=.25, stellar_rar_resolution=resolution)))
            beams = rasters(sky)
            (high/"beam_rotation.json").write_text(json.dumps(beams["l13"]))
            sky["l12"]["beam_rotation"] = beams["l12"]
            with patch("g451_joint_rar.paired_views", return_value=json.loads(json.dumps(sky["l12"]))):
                result, _ = run(base, record)
            self.assertEqual(result["stellar_selection"]["common_threshold_interval"], [0., .75])
            self.assertTrue(result["stellar_selection"]["all_four_selected"])
            self.assertEqual(result["status"], "coarse_cdm_inside_outer_radius")
            for k in LEVELS:
                self.assertEqual(result["particle_profiles"][k]["l"]["apertures"][-1]["coarse_cdm_count"], 1)
            for k in LEVELS:
                self.assertEqual(result["rotation_shape"][k]["matched_beams"]["status"], "no_shared_radial_interval")
            spin = result["stellar_spin"]
            self.assertEqual(spin["single_star_dependent_frames"], [])
            self.assertEqual(spin["l12_l13_oriented_axis_angle_deg"], {"l": 0., "q": 90.})
            for per_model in spin["frames"].values():
                for frame in per_model.values():
                    self.assertAlmostEqual(frame["effective_stellar_count"], 3.)
                    self.assertEqual(frame["leave_one_out_spin"],
                                     dict(defined_axes=3, undefined_axes=0, maximum_axis_change_deg=0.))
            json.dumps(result, allow_nan=False)

            wrong_frame = deepcopy(high_native["models"]["q"]["group"])
            wrong_frame["kinematics"]["spin_axis"] = [0., 1., 0.]
            with self.assertRaisesRegex(ValueError, "different stellar association or frame"):
                stellar_spin(Path(record["snapshots"]["l13"]["q"]), wrong_frame, .25)

            modified = deepcopy(high_native)
            modified["models"]["q"]["rings"][7]["g_rot"] *= 1.2
            (pair/"stellar_rar.json").write_text(json.dumps(modified))
            with self.assertRaisesRegex(ValueError, "Different L13 native force or streaming sample"):
                run(base, record)


if __name__ == "__main__":
    unittest.main()
