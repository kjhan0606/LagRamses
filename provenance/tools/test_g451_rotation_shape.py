"""Regression tests for the radial comparison, without simulation output."""
from copy import deepcopy
import unittest

from g451_rotation_shape import compare
from test_g451_sky_rotation import synthetic_annulus


def fixture():
    radii = [1., 2., 4.]
    native = dict(stage="l13-z4", aexp=.2, models={}, proper_radii_kpc=radii,
                  native_streaming_radii_kpc=dict.fromkeys("lq", radii))
    direct = dict(stage=native["stage"], status="evaluated", radii_kpc=radii, models={})
    for m, speeds in zip("lq", ([40., 40., 40.], [-20., -40., -80.]), strict=True):
        rows = [dict(radius_kpc=r, vphi_kms=v, vc_relative_kms=abs(v),
                     flags=[], source_window="full", g_bar=dict.fromkeys(("base", "fine", "wide"), 1e-10/r))
                for r, v in zip(radii, speeds, strict=True)]
        native["models"][m] = dict(status="stellar_frame", stars=30, rings=rows)
        direct["models"][m] = dict(views=[
            dict(inclination_deg=60, azimuth_deg=pa,
                 rings=[dict(radius_kpc=r, projected_kms=scale*v, status="ok")
                        for r, v in zip(radii, speeds, strict=True)])
            for pa, scale in ((0, 1.), (45, 1.4))])
    beams = dict(stage=native["stage"], status="evaluated",
                 series=[dict(deepcopy(direct), beam_fwhm_proper_kpc=w) for w in (0., .5, 1.)])
    return native, direct, beams


def projection_control(*, matched, ratio=1., gap=False):
    """The only change at unit speed ratio is the radial distribution of emission."""
    from test_g451_projection_chain import synthetic_pair
    native, direct = synthetic_pair(ratio, gap=gap, beams=True, matched_emission=matched)
    native.update(aexp=.25, proper_radii_kpc=list(native["proper_radii_kpc"]))
    for row in native["models"].values():
        row.update(stars=30, status="stellar_frame")
        for ring in row["rings"]:
            ring.update(vc_relative_kms=ring["vphi_kms"], source_window="full")
    beams = direct.pop("beam_rotation")
    return compare(native, direct, beams)


class ShapeTest(unittest.TestCase):
    def test_normalization_and_spin_direction_do_not_change_slope(self):
        report = compare(*fixture())
        self.assertEqual(report["status"], "matched_views")
        for item in report["intervals"]:
            self.assertAlmostEqual(item["q_minus_l"]["velocity_slope"], 1.)
            for row in item["inclinations"][0]["q_minus_l"]:
                self.assertAlmostEqual(row["velocity_slope"]["min"], 1.)
                self.assertAlmostEqual(row["rar_residual_slope"]["max"], 2.)

    def test_never_switch_sightlines_between_rings_or_beams(self):
        n, d, b = fixture()
        d["models"]["l"]["views"][0]["rings"][1]["status"] = "unbracketed_radius"
        b["series"][2]["models"]["l"]["views"][1]["rings"][1]["status"] = "underresolved"
        self.assertEqual(compare(n, d, b)["status"], "native_only")
        self.assertEqual(compare(n, d)["status"], "matched_views")
        d["models"]["l"]["views"][1]["rings"][0]["projected_kms"] *= -1
        self.assertEqual(compare(n, d)["intervals"][0]["inclinations"][0]["q_minus_l"], [])

    def test_beam_changes_shape_on_the_same_sightline(self):
        n, d, b = fixture()
        b["series"][2]["models"]["q"]["views"][0]["rings"][1]["projected_kms"] *= .5
        diff = compare(n, d, b)["intervals"][0]["inclinations"][0]["q_minus_l"]
        self.assertAlmostEqual(diff[0]["velocity_slope"]["min"], 1.)
        self.assertAlmostEqual(diff[-1]["velocity_slope"]["min"], 0.)
        self.assertAlmostEqual(diff[-1]["velocity_slope"]["max"], 1.)

    def test_no_gap_reversal_or_stellar_substitution(self):
        n, d, b = fixture()
        row = n["models"]["l"]["rings"][1]
        row["vphi_kms"] *= -1
        self.assertEqual(compare(n, d, b)["intervals"], [])
        row["vphi_kms"] *= -1
        row["flags"] = ["bad"]
        n["native_streaming_radii_kpc"]["l"] = [1., 4.]
        self.assertEqual(compare(n, d, b)["status"], "no_shared_radial_interval")
        n["models"]["q"].update(stars=0, status="no_stars", rings=[])
        self.assertEqual(compare(n)["status"], "no_stellar_pair")
        with self.assertRaises(ValueError):
            compare(n, d, b)

    def test_source_window_and_outward_force(self):
        n, d, b = fixture()
        n["models"]["q"]["rings"][0].update(source_window="inner", vc_relative_kms=None)
        interval = compare(n, d, b)["intervals"][0]
        self.assertIsNone(interval["q_minus_l"]["relative_force_speed_slope"])
        self.assertIsNone(interval["inclinations"][0]["q_minus_l"][0]["rar_residual_slope"])
        self.assertAlmostEqual(interval["q_minus_l"]["velocity_slope"], 1.)

    def test_reject_wrong_radius_epoch_or_duplicate_view(self):
        for case in range(3):
            n, d, b = fixture()
            if case == 0:
                d["models"]["q"]["views"][1]["rings"][0]["radius_kpc"] = 2.
            elif case == 1:
                b["series"][1]["stage"] = "l13-z9"
            else:
                d["models"]["q"]["views"][0]["azimuth_deg"] = 45
            with self.assertRaises(ValueError):
                compare(n, d, b)

    def test_fit_at_force_radius_with_different_emission_weights(self):
        n, d, _ = fixture()
        for m in "lq":
            for i, r in enumerate(n["proper_radii_kpc"]):
                n["models"][m]["rings"][i]["vphi_kms"] = 40*r
                weights = [1., 5.] if (i % 2 == 0) == (m == "l") else [5., 1.]
                fit = synthetic_annulus(r, [-.18, .18], weights)
                for view in d["models"][m]["views"]:
                    view["rings"][i] = fit
        for item in compare(n, d)["intervals"]:
            diff = item["inclinations"][0]["q_minus_l"][0]
            self.assertAlmostEqual(diff["velocity_slope"]["median_difference"], 0., places=11)

    def test_projection_chain_uses_common_beams_and_loses_unbracketed_rings(self):
        report = projection_control(matched=False, ratio=1.12)
        self.assertEqual(report["status"], "matched_views")
        self.assertEqual(len(report["intervals"]), 2)
        for item in report["intervals"]:
            changes = item["inclinations"][0]["q_minus_l"]
            self.assertEqual(len(changes), 4)
            self.assertAlmostEqual(changes[0]["velocity_slope"]["max"], 0., places=11)
        self.assertEqual(projection_control(matched=False, gap=True)["status"], "native_only")

    def test_identical_velocity_fields_different_emission_profiles(self):
        for matched in (True, False):
            report = projection_control(matched=matched)
            self.assertEqual(report["status"], "matched_views")
            changes = report["intervals"][0]["inclinations"][0]["q_minus_l"]
            slopes = [row["velocity_slope"]["median_difference"] for row in changes]
            self.assertAlmostEqual(slopes[0], 0., places=11)
            if matched:
                for value in slopes:
                    self.assertAlmostEqual(value, 0., places=11)
            else:
                self.assertLess(abs(slopes[1]), .01)
                self.assertLess(slopes[2], -.1)
                self.assertLess(slopes[3], -.1)


if __name__ == "__main__":
    import json
    rows = []
    for matched, ratio in ((True, 1.), (False, 1.), (False, 1.12)):
        report = projection_control(matched=matched, ratio=ratio)
        rows.append(dict(matched_emission=matched, speed_ratio=ratio, series=report["series"],
                         intervals=[dict(radii_kpc=row["radii_proper_kpc"],
                                         q_minus_l=[x["velocity_slope"]["median_difference"]
                                                    for x in row["inclinations"][0]["q_minus_l"]])
                                    for row in report["intervals"]]))
    print(json.dumps(dict(synthetic_disc_tests=rows), allow_nan=False, indent=2))
