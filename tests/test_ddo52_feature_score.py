"""Synthetic blind prediction, observation selection and error propagation for DDO 52."""
import csv
from io import BytesIO
from itertools import product
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "provenance/tools"))
import ddo52_feature_score as method
from ddo154_feature_uncertainty import sensitivity


class FeatureScoreTest(unittest.TestCase):
    def test_post_score_tie(self):
        v = np.array([20.,30.,50.])
        e = np.array([2.,4.,6.])
        _,(w,) = method.contrast_weights(np.log10(method.PRIMARY),1)
        for direction in (-1,1):
            tie = method.speed_contrast(v+direction*np.sign(w)*e*.3,w)
            case = dict(qumond_dex=tie+.05,halo_dex=tie-.05)
            report = method.midpoint_sensitivity(v,e,case)
            self.assertAlmostEqual(report["reported_error_scale_at_tie"],.3)
            for dv in [*np.diag(report["one_ring_shift_kms"]),report["simultaneous_shift_kms"]]:
                self.assertAlmostEqual(method.speed_contrast(v+dv,w),tie)
            frac = report["equal_fractional_error_at_tie"]
            self.assertAlmostEqual(method.speed_contrast(v*(1+direction*np.sign(w)*frac),w),tie)
            angle = method.REFERENCE_INCLINATION_DEG
            shift = direction*np.sign(w)*report["inclination_half_range_at_tie_deg"]
            self.assertAlmostEqual(method.speed_contrast(v/np.sin(np.deg2rad(angle-shift)),w),tie)
            self.assertEqual(method.midpoint_sensitivity(v,e*.1,case)["status"],"outside reported box")
            self.assertEqual(method.midpoint_sensitivity(v,e*20,case)["status"],"tie inside reported box")
        self.assertEqual(method.midpoint_sensitivity(v,-e,case)["status"],"unavailable")
        self.assertEqual(method.midpoint_sensitivity(v,e,dict(qumond_dex=0,halo_dex=0))["status"],
                         "identical predictions")

    def test_shared_fractional_calibration(self):
        v = np.array([20.,30.,50.])
        case = dict(qumond_dex=-.2,halo_dex=.2)
        _,(w,) = method.contrast_weights(np.log10(method.PRIMARY),1)
        for frac in (np.full(3,.1),np.array([.1,.15,.2])):
            model = method.midpoint_sensitivity(v,v*frac,case)["common_calibration_independent_remainder"]
            self.assertAlmostEqual(model["max_fractional_sigma"],.1)
            cov = np.diag(frac**2-.1**2)+.1**2
            self.assertAlmostEqual(model["minimum_sigma_dex"]**2,4*(w@cov@w)/np.log(10)**2)

    def test_covariance_projections(self):
        # Construct a valid Gram matrix at both endpoints of every projection.
        for a,d in ((np.array([-2.,5.,-1.]),2.1),(np.array([3.,4.,5.]),.2)):
            info = method.covariance_requirements(a,d)
            for row,(i,j,k) in zip(info["pairwise_projections"],[(0,1,2),(0,2,1),(1,2,0)],strict=True):
                for key in ("minimum","maximum"):
                    r = row[key]
                    vectors = np.zeros((3,2))
                    vectors[i] = [1,0]
                    vectors[j] = [r,np.sqrt(1-r*r)]
                    pair = a@vectors
                    vectors[k] = -np.sign(a[k])*pair/np.linalg.norm(pair)
                    self.assertLessEqual(np.linalg.norm(a@vectors),d+1.e-12)
                    if abs(r)<1:
                        self.assertAlmostEqual(np.linalg.norm(a@vectors),d)
            f = info["max_common_independent_variance_fraction"]
            self.assertAlmostEqual(f*(a@a)+(1-f)*info["minimum_sigma_dex"]**2,d*d)
        self.assertEqual(method.covariance_requirements([1,4,1],1)["status"],"unattainable")
        exact = method.covariance_requirements([0,0,1],1)
        self.assertEqual(exact["max_common_independent_variance_fraction"],1)
        self.assertTrue(all(r["status"]=="undefined zero marginal" for r in exact["pairwise_projections"]))
        wide = method.covariance_requirements([1,1,1],3)
        self.assertTrue(all((r["minimum"],r["maximum"])==(-1.,1.) for r in wide["pairwise_projections"]))

    def test_exact_box_and_correlation_limits(self):
        v = np.array([24., 36., 41.])
        err = np.array([4., 1., 2.])
        observed = method.observed_contrast(v, err)
        reference, contrast = sensitivity(np.array(method.PRIMARY), np.eye(3), v, err)
        for key in ("contrast_dex", "diagonal_sigma_dex", "all_correlations_sigma_bounds_dex"):
            np.testing.assert_allclose(observed[key], reference[key], atol=1e-14)
        values = [contrast(v + err * signs) for signs in product((-1, 1), repeat=3)]
        np.testing.assert_allclose(observed["ringwise_box_dex"], [min(values), max(values)])
        self.assertAlmostEqual(method.observed_contrast(v*1.3, err*1.3)["contrast_dex"], observed["contrast_dex"])
        delta = .05
        f = np.tanh(np.log(10) * delta / 8)
        box = method.observed_contrast(np.ones(3), np.full(3, f))["ringwise_box_dex"]
        np.testing.assert_allclose(box, [-delta/2, delta/2])

    def test_inclination_midpoint_from_projected_speeds(self):
        base_speeds = np.array([24., 36., 41.])
        inclination = method.REFERENCE_INCLINATION_DEG
        projected = base_speeds * np.sin(np.deg2rad(inclination))
        _, (weights,) = method.contrast_weights(np.log10(method.PRIMARY), 1)
        base = method.speed_contrast(base_speeds, weights)
        self.assertEqual(method.inclination_half_range_at_midpoint(0.), 0.)
        for gap in (.02, .05, .10, 4.):
            delta = method.inclination_half_range_at_midpoint(gap)
            limits = (inclination - delta, min(inclination + delta, 90.))
            self.assertGreater(limits[0], 0.)
            shifts = [method.speed_contrast(projected / np.sin(np.deg2rad(corner)), weights) - base
                      for corner in product(limits, repeat=3)]
            np.testing.assert_allclose((min(shifts), max(shifts)), (-gap/2, gap/2), atol=1e-14)
            self.assertAlmostEqual(shifts[0], 0.)
            self.assertAlmostEqual(shifts[-1], 0.)

    def test_ordering_at_the_boundary_and_when_speeds_can_reach_zero(self):
        case = dict(qumond_dex=.1, halo_dex=-.1)
        for bounds, expected in (([.01,.03], "qumond closer"), ([-.04,-.01], "halo closer"),
                                 ([0.,.03], "ordering unresolved"), ([None,None], "ordering unresolved")):
            result = method.compare(dict(contrast_dex=.02, ringwise_box_dex=bounds), case)
            self.assertEqual(result["box_ordering"], expected)
        self.assertEqual(method.compare({"contrast_dex":.2}, dict(qumond_dex=.1, halo_dex=.1))["box_ordering"],
                         "identical predictions")
        obs = method.observed_contrast(np.ones(3), np.array([0., 1., 0.]))
        self.assertIsNone(obs["ringwise_box_dex"][0])
        self.assertAlmostEqual(obs["ringwise_box_dex"][1], 2*np.log10(2.))
        invalid = method.observed_contrast(np.array([0., 2., 3.]), np.zeros(3))
        self.assertEqual(method.compare(invalid, case)["box_ordering"], "unavailable")
        no_error = method.observed_contrast(np.ones(3), np.array([-1., 2., 3.]))
        self.assertEqual(no_error["contrast_dex"], 0.)
        self.assertEqual(method.compare(no_error, case)["box_ordering"], "unavailable")

    def test_freeze_then_score_with_synthetic_files(self):
        # Default scoring can use a table with all fitted rotation speeds masked.
        lines = [b"# table\n", b"9 hidden\n"]
        for angle, v in zip(method.PRIMARY, (10., 15., 20.)):
            lines.append(f"{angle} - - - - - {v} 0.3 - - - -\n".encode())
        with self.assertRaisesRegex(ValueError, "duplicate"):
            method.observed_rings(BytesIO(b"".join(lines + lines[2:3])))
        np.testing.assert_equal(method.observed_rings(BytesIO(b"".join(lines)))[0], [10.,15.,20.])
        # Only the middle ring has a pressure correction in this synthetic table.
        raw_rotation = [10., 12., 20.]
        for i, v in enumerate(raw_rotation, start=2):
            lines[i] = lines[i].replace(b" - - -", f" - {v} -".encode(), 1)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            archive = root / "synthetic.zip"
            with ZipFile(archive, "w") as data:
                data.writestr(method.MEMBER, b"".join(lines))
            features, scenarios = [], []
            for w in method.REDUCTIONS:
                for model, c in (("qumond",.08), ("newtonian",.03),
                                 ("nfw_plus_baryons",.01), ("dc14_plus_baryons",.06)):
                    features.append((w, model, *method.PRIMARY, True, c))
                for ds, dc in sorted(method.OFFSETS):
                    scenarios.append((w, ds, dc, .01, .06 if ds >= 0 else ""))
            tables = {"predicted_features.csv": (["weighting","model","left_arcsec","centre_arcsec",
                                                  "right_arcsec","primary","contrast_dex"], features),
                      "halo_sensitivity.csv": (["weighting","stellar_offset_dex","concentration_offset_dex",
                                               "primary_contrast_dex","dc14_primary_contrast_dex"], scenarios)}
            for name, (header, rows) in tables.items():
                with (root/name).open("w", newline="") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(header)
                    writer.writerows(rows)
            (root/"COMPLETE").write_text("FIELD_PREDICTIONS_COMPLETE\n")
            for name in ("analysis_revision.txt","binary_revision.txt"):
                (root/name).write_text("1"*40+"\n")
            manifest = [f"{method.sha256(root/name)}  {name}" for name in
                        (*tables, "analysis_revision.txt", "binary_revision.txt")]
            (root/"results.sha256").write_text("\n".join(manifest)+"\n")
            with patch.object(method, "ARCHIVE_SHA256", method.sha256(archive)):
                frozen = root/"predictions.json"
                method.write_frozen(frozen, method.freeze(root))
                result = method.score(frozen, archive)
                np.testing.assert_equal(result["circular_speed_km_s"], [10.,15.,20.])
                self.assertEqual(len(result["sensitivity"]), 36)
                self.assertEqual(result["primary"]["weighting"], "natural")
                self.assertEqual(result["primary"]["halo_model"], "nfw_plus_baryons")
                self.assertAlmostEqual(
                    result["primary"]["independent_inclination_half_range_at_midpoint_deg"],
                    method.inclination_half_range_at_midpoint(.07),
                )
                self.assertEqual(json.loads(frozen.read_text())["inclination_reference_deg"], 55.1)
                self.assertIn("unavailable", result["orderings_across_halo_offsets"]["natural"]["dc14_plus_baryons"])
                self.assertTrue(any(r["box_ordering"] == "unavailable" for r in result["sensitivity"]))
                self.assertEqual(result["frozen_sha256"], method.sha256(frozen))
                augmented = method.score(frozen, archive, pressure=True)
                shift = augmented.pop("pressure_correction")
                self.assertEqual(augmented, result)
                self.assertAlmostEqual(shift["circular_minus_rotation_contrast_dex"], 2*np.log10(15/12))
                self.assertAlmostEqual(shift["rotation_contrast_dex"] + shift["circular_minus_rotation_contrast_dex"],
                                       result["observation"]["contrast_dex"])
                json.dumps(result, allow_nan=False)
                with frozen.open("ab") as stream:
                    stream.write(b" ")
                with self.assertRaisesRegex(ValueError, "recorded checksum"):
                    method.score(frozen, archive)
                with (root/"halo_sensitivity.csv").open("a") as stream:
                    stream.write("\n")
                with self.assertRaisesRegex(ValueError, "Checksum mismatch"):
                    method.freeze(root)


if __name__ == "__main__":
    unittest.main()
