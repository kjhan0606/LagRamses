"""Synthetic G451 projection, equal-acceleration comparison and epoch selection."""
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from g451_equal_acceleration import compare, compare_beams
from g451_l13_history import projection_decision
from g451_sky_rotation import paired_views
from ramses_snapshot_units import M_PER_KPC


RADII = (1., 2., 4.)
BULK = np.array([73., -18., 42.])


def synthetic_pair(speed_ratio=1., *, gap=False, beams=False, matched_emission=False):
    """Two thin discs with prescribed kinematics and an independent common g_bar table."""
    native = dict(stage="l13-z3", models={}, proper_radii_kpc=RADII,
                  common_streaming_rings=[dict(radius_kpc=r) for r in RADII])
    for model, factor in (("l", 1.), ("q", speed_ratio)):
        rings = []
        for r in RADII:
            speed = 40. * r * factor
            g = (speed * 1000.)**2 / (r * M_PER_KPC)
            rings.append(dict(radius_kpc=r, flags=[], vphi_kms=speed, g_grav=g, g_rot=g,
                              g_bar={k: 8.e-11 * scale / r for k, scale in
                                     (("base", .99), ("fine", 1.), ("wide", 1.01))}))
        group = dict(centre_box=[.5]*3, kinematics=dict(spin_axis=[0., 0., 1.], bulk_velocity_kms=BULK.tolist()))
        native["models"][model] = dict(group=group, rings=rings)

    def gas(handle, *_):
        # Inject just after the AMR reader. No field solve or gas evolution is implied.
        q = Path(handle.filename).stem == "q"
        phi = np.arange(64)*2*np.pi/64
        direction = np.column_stack((np.cos(phi), np.sin(phi), np.zeros_like(phi)))
        normal = np.array([0., 0., 1.])
        tangent = np.cross(normal, direction)
        for radius in RADII:
            for scale, weight in zip((.75, 1.25), ((1., 9.) if q and not matched_emission else (9., 1.)), strict=True):
                if gap and q and radius == 2. and scale < 1.:
                    continue
                r = scale * radius
                v = 40.*r*(speed_ratio if q else 1.)*tangent + (9.-3.*r)*direction + (5.+r)*normal
                yield r*direction, v+BULK, np.full_like(phi, weight), .01

    with TemporaryDirectory() as folder, patch("g451_sky_rotation.leaf_chunks", side_effect=gas):
        paths = {m: Path(folder)/f"{m}.h5" for m in "lq"}
        for f in paths.values():
            with h5py.File(f, "w") as h:
                h.create_group("header").attrs.update(dict(
                    aexp=.25, boxlen_ini=10., h0=70., omega_m=.3, omega_k=0., omega_l=.7))
        if beams:
            # Keep the Gaussian test small. The direct tests use all 24 orientations.
            with patch("g451_sky_rotation.AZIMUTHS", (0,)), patch("g451_sky_rotation.INCLINATIONS", (60,)):
                sky = paired_views(paths, native, beam_widths=(0., .5, 1.))
        else:
            sky = paired_views(paths, native)
    return native, sky


def summary(report):
    contrasts = [view["fine_median"] for pair in report["comparisons"] for sample in pair["samples"]
                 for view in sample["q_minus_l_projected_dex"]]
    return dict(decision=projection_decision(report, "z3"), samples=len(contrasts),
                inclinations=report["outward_low_acceleration"]["common_projected_inclinations_deg"],
                ranges_dex=[min(contrasts), max(contrasts)] if contrasts else None)


def measure_case(ratio):
    native, sky = synthetic_pair(ratio)
    old = deepcopy(sky)
    for data in old["models"].values():
        for view in data["views"]:
            for row in view["rings"]:
                row["projected_kms"] = row["annular_fit_kms"]
    return dict(speed_ratio=ratio, injected_dex=float(2*np.log10(ratio)),
                annular=summary(compare(native, old)), at_radius=summary(compare(native, sky)))


def beam_cases():
    native, sky = synthetic_pair(beams=True)
    output = []
    for beam in compare_beams(native, sky["beam_rotation"], sky)["beams"]:
        responses = [view["angular_response_fine_dex"] for pair in beam["comparisons"]
                     for sample in pair["samples"] for view in sample["q_minus_l_projected_dex"]]
        ranges = {name: [min(row[name] for row in responses), max(row[name] for row in responses)]
                  for name in ("pixelization_dex", "gaussian_smoothing_dex", "sightline_selection_dex",
                               "total_change_dex")}
        output.append(dict(fwhm_kpc=beam["beam_fwhm_proper_kpc"], **summary(beam), **ranges))
    return output


class ProjectionChain(unittest.TestCase):
    def test_null_and_injected_signal(self):
        for ratio in (1., 1.12):
            case = measure_case(ratio)
            for method, factor in (("annular", 1.5), ("at_radius", 1.)):
                estimate = case[method]
                self.assertEqual(estimate["decision"], "outward_low_acceleration")
                self.assertEqual(estimate["inclinations"], [45, 60, 75])
                np.testing.assert_allclose(estimate["ranges_dex"], 2*np.log10(ratio*factor), atol=2.e-13, rtol=0)

    def test_missing_inner_support_does_not_trigger_early_stop(self):
        native, sky = synthetic_pair(gap=True)
        self.assertTrue(all(v["rings"][1]["status"] == "unbracketed_radius"
                            for v in sky["models"]["q"]["views"]))
        result = summary(compare(native, sky))
        self.assertEqual(result["decision"], "no_matched_projection")
        self.assertEqual(result["samples"], 0)

    def test_finite_beam_is_reported_separately(self):
        rows = beam_cases()
        self.assertEqual([row["fwhm_kpc"] for row in rows], [0., .5, 1.])
        for row in rows:
            self.assertGreater(row["samples"], 0)
            self.assertTrue(np.isfinite(row["ranges_dex"]).all())
            np.testing.assert_allclose(row["total_change_dex"], row["ranges_dex"], atol=1.e-13)
            np.testing.assert_allclose(row["sightline_selection_dex"], 0., atol=1.e-13)
        np.testing.assert_allclose(rows[0]["gaussian_smoothing_dex"], 0., atol=1.e-13)
        self.assertGreater(rows[-1]["gaussian_smoothing_dex"][1], .1)


if __name__ == "__main__":
    print(json.dumps(dict(controls=[measure_case(r) for r in (1., 1.12)],
                          gap=summary(compare(*synthetic_pair(gap=True))),
                          beam_null=beam_cases()), indent=2, allow_nan=False))
