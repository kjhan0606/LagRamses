"""The original G451 observer must not select RARs by common radius."""
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from g451_epoch_contrasts import contrasts
from g451_stellar_watch import review, verdict
from test_g451_equal_acceleration import reports
import test_g451_stellar_watch as observer


def sample(*, same_radius=False, overlap=True, projection="evaluated"):
    """Use the actual three-mesh interpolation and the original nine radii."""
    fixture = observer.Stars()
    fixture.setUp()
    profile = fixture.p
    radii = profile["proper_radii_kpc"]
    allowed = dict(l=[1., 2.], q=[1., 2.] if same_radius else [4., 8.])
    profile["native_streaming_radii_kpc"] = allowed
    profile["common_streaming_rings"] = [dict(radius_kpc=r) for r in allowed["q"] if r in allowed["l"]]
    fields = {}
    for model in "lq":
        start = radii.index(allowed[model][0])
        # The two log10 accelerations of each accepted pair are -10 and -11,
        # or -12 and -13 for the disjoint QUMOND branch.
        shift = 2 if model == "q" and not overlap else 0
        fields[model] = [-10. - i + start - shift for i in range(len(radii))]
    native, sky = reports(fields["q"], l_gbar=fields["l"], radii=radii)
    sky.update(stage=profile["stage"], radial_method="linear")
    for model in "lq":
        rings = native["models"][model]["rings"]
        profile["models"][model].update(rings=rings, status="stellar_frame")
        for ring in rings:
            ring.update(vc_relative_kms=abs(ring["vphi_kms"]), source_window="full")
            if ring["radius_kpc"] not in allowed[model]:
                ring["flags"].append("underresolved")
        for view in sky["models"][model]["views"]:
            if model == "q" and projection == "different_inclination":
                view["inclination_deg"] = 45
            for ring, radius in zip(view["rings"], radii, strict=True):
                ring["radius_kpc"] = radius
    if projection == "failed":
        sky = dict(status="failed", diagnostic="projected_rotation.err")
    return fixture.a, profile, contrasts(profile, sky), fixture.res


class Comparisons(unittest.TestCase):
    def test_disjoint_radii_common_acceleration(self):
        result = verdict(*sample())
        self.assertEqual(result["fixed_radius_status"], "no_common_rotation_interval")
        self.assertEqual(result["native_rar_status"], "candidate")
        self.assertEqual(result["projected_rar_status"], "candidate")
        self.assertEqual(result["rar_inclinations_deg"], [60])
        self.assertTrue(result["lcdm_resolution"]["meets_target"])

    def test_common_radii_disjoint_acceleration(self):
        result = verdict(*sample(same_radius=True, overlap=False))
        self.assertEqual(result["fixed_radius_status"], "candidate")
        self.assertEqual(result["native_rar_status"], "no_shared_low_acceleration")
        self.assertEqual(result["projected_rar_status"], "no_shared_low_acceleration")

    def test_both_or_neither(self):
        for same in (True, False):
            result = verdict(*sample(same_radius=same, overlap=same))
            for field in ("fixed_radius_status", "native_rar_status", "projected_rar_status"):
                self.assertEqual(result[field] == "candidate", same)

    def test_projection_loss_preserves_intrinsic_measurement(self):
        for case, expected in (("failed", "projection_failed"),
                               ("different_inclination", "no_shared_projected_inclination")):
            result = verdict(*sample(projection=case))
            self.assertEqual(result["native_rar_status"], "candidate")
            self.assertEqual(result["projected_rar_status"], expected)
            self.assertEqual(result["rar_inclinations_deg"], [])

    def test_disjoint_radius_still_requires_resolution_and_stable_spin(self):
        for test in ("resolution", "spin"):
            audit, profile, comp, resolution = sample()
            if test == "resolution":
                halo = resolution["models"]["l"]["overdensity_at_stellar_centre"]
                halo["fine_cdm_count_bounds"][0] = 999999
            else:
                spin = profile["models"]["q"]["group"]["kinematics"]["leave_one_out_spin"]
                spin.update(defined_axes=2, undefined_axes=1)
            result = verdict(audit, profile, comp, resolution)
            for label in ("native_rar_status", "projected_rar_status"):
                self.assertEqual(result[label], "insufficient_resolution_or_spin")

    def test_mixed_epochs_radii_or_sightlines(self):
        for edit in ("epoch", "radii", "sightline"):
            audit, profile, comp, resolution = sample()
            low = comp["equal_acceleration"]["outward_low_acceleration"]
            if edit == "epoch":
                comp["aexp"] = .3
            elif edit == "radii":
                low["native_intervals"][0]["segments_proper_kpc"]["l"] = [1., 4.]
            else:
                low["common_projected_inclinations_deg"] = [45]
            with self.assertRaises(ValueError):
                verdict(audit, profile, comp, resolution)


def bundle(directory, marker, files):
    directory.mkdir()
    lines = []
    for name, data in files.items():
        raw = data if isinstance(data, str) else json.dumps(data)
        (directory/name).write_text(raw)
        lines.append(f"{hashlib.sha256(raw.encode()).hexdigest()}  {name}\n")
    (directory/"artifacts.sha256").write_text("".join(lines))
    (directory/"COMPLETE").write_text(marker+" z4\n")


class CompletedObserver(unittest.TestCase):
    def test_replay_checks_products_without_hydro_or_scheduler(self):
        audit, profile, comp, res = sample()
        audit.update(pair="51", writers=dict(l="41", q="42"))
        rev = "c"*40
        with TemporaryDirectory() as root:
            base = Path(root)
            rar, resolution, watch = [base/f"g451_{name}_52" for name in
                                      ("rar_epoch", "resolution", "stellar_watch")]
            bundle(rar, "G451_RAR_EPOCH_VERIFIED", {"pair.json": profile, "epoch_contrasts.json": comp,
                                                    "revision.txt": rev})
            bundle(resolution, "G451_RESOLUTION_VERIFIED", {"resolution.json": res, "stellar_rar.json": profile,
                                                           "revision.txt": rev})
            products = "".join(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f}\n"
                               for d in (rar, resolution) for f in (d/"COMPLETE", d/"artifacts.sha256"))
            bundle(watch, "G451_STELLAR_WATCH_VERIFIED", {"products.sha256": products, "audit.json": audit,
                                                         "revision.txt": rev, "request.txt": rev+" z4 51 41 42 40"})
            with patch("g451_stellar_watch.audit_writer", side_effect=AssertionError):
                self.assertEqual(review(base, "52"), verdict(audit, profile, comp, res))
            (rar/"epoch_contrasts.json").write_text("{}")
            with self.assertRaisesRegex(ValueError, "Checksum"):
                review(base, "52")
