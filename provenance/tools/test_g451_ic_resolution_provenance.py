"""Keep the G451 resolution comparison bound to verified executable provenance."""
import hashlib
from contextlib import chdir
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from g451_ic_resolution import (
    comparison_inputs, digest, initial_balance_marker, restart_parent, streaming_contrast_change,
    stellar_centre_match, stellar_resolution,
    verify_executables, verify_restart_executables, verify_snapshot,
)
from g451_l13_history import EPOCHS


class StellarResolution(unittest.TestCase):
    @staticmethod
    def catalogue(*positions, first_id=1, half_width=1.):
        candidates = [dict(first_star_id=first_id + i, centre_box=[x, .1, .2],
                           stellar_mass_msun=100. - i,
                           g451_gas_aperture=dict(half_width_proper_kpc=half_width, mass_fraction=.8))
                      for i, x in enumerate(positions)]
        return dict(selected=candidates[0], stellar_centres=candidates)

    @staticmethod
    def compare(coarse, fine):
        models = {model: dict(snapshots=["a", "b"], l12=dict(box_kpc=100.), l13=dict(box_kpc=100.))
                  for model in "lq"}
        values = dict(fine=.1, min=.08, max=.12)
        ring = dict(radius_kpc=2., q_minus_l_dex=dict(gravity=values, rotation=values))
        parameters = dict(aexp=EPOCHS["z29"], proper_radii_kpc=[1., 2.], common_streaming_rings=[ring])
        profiles = [dict(parameters, models=frame) for frame in (coarse, fine)]
        with (patch("g451_rar_epoch.paired_epoch", side_effect=profiles),
              patch("g451_equal_acceleration.resolution_contrast", return_value={"status": "measured"})):
            return stellar_resolution(models, "z29")

    def test_periodic_neighbours_with_independent_stellar_ids_and_model_positions(self):
        result = self.compare(dict(l=self.catalogue(.999, .35), q=self.catalogue(.53)),
                              dict(l=self.catalogue(.001, .35, first_id=81), q=self.catalogue(.54)))
        self.assertEqual(result["status"], "measured")
        self.assertEqual(len(result["shared_resolved_radii"]), 1)
        left = result["stellar_centre_matches"]["l"]
        self.assertAlmostEqual(left["separation_proper_kpc"], .2)
        self.assertEqual(left["status"], "matched")
        self.assertEqual(result["equal_acceleration"]["status"], "measured")

    def test_mass_ranking_change_cannot_be_reported_as_resolution_change(self):
        # Both density peaks are inside the search radius, but the more
        # massive association selected on L12 now ranks second on L13.
        same = self.catalogue(.9)
        result = self.compare(dict(l=same, q=self.catalogue(.40, .415)),
                              dict(l=same, q=self.catalogue(.414, .401)))
        self.assertEqual(result["status"], "unverified_stellar_match")
        self.assertEqual(result["stellar_centre_matches"]["q"]["status"], "different_nearest_centre")
        self.assertFalse(result["shared_resolved_radii"])
        self.assertFalse(result["equal_acceleration"]["comparisons"])
        self.assertTrue(result["profiles"]["l12"]["common_streaming_rings"])
        json.dumps(result, allow_nan=False)

    def test_nonmutual_neighbour_tie_and_aperture_bound(self):
        single = self.catalogue(.41)
        for alternatives, reason in ((self.catalogue(.40, .409), "different_nearest_centre"),
                                     (self.catalogue(.40, .42), "ambiguous_nearest_centre"),
                                     (self.catalogue(.395, half_width=.3), "disjoint_inscribed_spheres")):
            for left, right in ((single, alternatives), (alternatives, single)):
                with self.subTest(reason=reason, left=left):
                    self.assertEqual(stellar_centre_match(left, right, 100.)["status"], reason)

    def test_pre_stellar_profiles_keep_their_unresolved_status(self):
        single = self.catalogue(.41)
        empty = dict(status="no_stars", rings=[], stellar_centres=[])
        result = self.compare(dict(l=single, q=empty), dict(l=single, q=single))
        self.assertEqual(result["status"], "no_common_resolved_stellar_radii")
        self.assertEqual(result["stellar_centre_matches"]["q"]["missing_levels"], ["l12"])
        self.assertEqual(result["equal_acceleration"]["status"], "no_common_stellar_streaming")
        self.assertFalse(result["shared_resolved_radii"])

    def test_stellar_rar_resolution_uses_only_shared_resolved_radii(self):
        def ring(radius, best, small, large):
            values = dict(fine=best, min=small, max=large)
            return dict(radius_kpc=radius, q_minus_l_dex=dict(gravity=values, rotation=values))

        parameters = dict(aexp=EPOCHS["z29"], proper_radii_kpc=[2., 4., 8.])
        coarse = dict(parameters, common_streaming_rings=[ring(2., .31, .3, .32), ring(4., .27, .22, .3)])
        fine = dict(parameters, common_streaming_rings=[ring(4., .4, .34, .46), ring(8., .5, .48, .52)])
        rows = streaming_contrast_change(coarse, fine)
        self.assertEqual([row["radius_kpc"] for row in rows], [4.])
        change = rows[0]["l13_minus_l12_dex"]["rotation"]
        self.assertAlmostEqual(change["fine"], .13)
        self.assertAlmostEqual(change["min"], .04)
        self.assertAlmostEqual(change["max"], .24)
        with self.assertRaisesRegex(ValueError, "same epoch"):
            streaming_contrast_change(coarse, dict(fine, aexp=EPOCHS["z39"]))

    def test_relative_gravity_can_be_defined_at_only_one_resolution(self):
        values = dict(fine=.1, min=.08, max=.12)
        both = dict(gravity=values, rotation=values)
        extended = dict(both, relative_gravity=values)
        def profile(channels):
            return dict(aexp=1., proper_radii_kpc=[8.],
                        common_streaming_rings=[dict(radius_kpc=8., q_minus_l_dex=channels)])

        for low, high in ((both, extended), (extended, both), (extended, extended)):
            row, = streaming_contrast_change(profile(low), profile(high))
            self.assertEqual(row["l13_minus_l12_dex"].keys(), low.keys() & high.keys())
            self.assertEqual(row["q_minus_l_at_l12_dex"], low)
            self.assertEqual(row["q_minus_l_at_l13_dex"], high)
        for missing in ("gravity", "rotation"):
            invalid = {key: value for key, value in extended.items() if key != missing}
            with self.assertRaisesRegex(ValueError, "gravity and rotation"):
                streaming_contrast_change(profile(invalid), profile(extended))


class ExecutableProvenance(unittest.TestCase):
    def write_run(self, parent, label, contents):
        run = parent / label
        run.mkdir()
        (run / "ramses_final3d").write_bytes(contents)
        digest = hashlib.sha256(contents).hexdigest()
        (run / "inputs.sha256").write_text(f"{digest}  ramses_final3d\n")
        return run

    def test_identical_executables_pass_for_both_models(self):
        with TemporaryDirectory() as folder:
            parent = Path(folder)
            low = self.write_run(parent, "low", b"one executable")
            high = self.write_run(parent, "high", b"one executable")
            for model in ("l", "q"):
                self.assertEqual(verify_executables(model, low, high)["mode"], "identical")

    def test_binary_changes_require_the_audited_qumond_build(self):
        with TemporaryDirectory() as folder:
            parent = Path(folder)
            low = self.write_run(parent, "low", b"original")
            high = self.write_run(parent, "high", b"other")
            with self.assertRaisesRegex(ValueError, "different executables"):
                verify_executables("l", low, high)
            with self.assertRaisesRegex(ValueError, "does not name one verified initialization relink"):
                verify_executables("q", low, high)
            (high / "ramses_final3d").write_bytes(b"not the recorded binary")
            with self.assertRaisesRegex(ValueError, "unrecorded executable"):
                verify_executables("q", low, high)

    def manifest(self, destination, paths, *, relative=None):
        destination.write_text("".join(f"{digest(p)}  {p.relative_to(relative) if relative else p}\n" for p in paths))

    def test_z71_requires_the_second_native_output_in_the_manifest(self):
        with TemporaryDirectory() as folder:
            run = Path(folder)
            marker = "G451_L13_Z71_VERIFIED l"
            (run / "COMPLETE").write_text(marker + "\n")
            self.manifest(run / "artifacts.sha256", [run / "COMPLETE"], relative=run)
            for number in (1, 2):
                path = run / f"output_{number:05d}/data_{number:05d}.h5"
                path.parent.mkdir()
                path.write_text(str(number))
            first = run / "output_00001/data_00001.h5"
            second = run / "output_00002/data_00002.h5"
            manifest = run / "checkpoint.sha256"
            self.manifest(manifest, [first], relative=run)
            with self.assertRaisesRegex(ValueError, "recorded native checkpoint"):
                verify_snapshot(run, marker, 2)
            self.manifest(manifest, [second], relative=run)
            self.assertEqual(verify_snapshot(run, marker, 2)[0], second)
            second.write_text("Then it changed")
            with self.assertRaises(subprocess.CalledProcessError):
                verify_snapshot(run, marker, 2)

    def test_z71_requires_the_original_restart_clock(self):
        with TemporaryDirectory() as folder:
            runs = Path(folder)
            parent = runs / "g451_l12_epoch_l_100"
            run = runs / "g451_l12_z71_l_101"
            parent.mkdir()
            run.mkdir()
            for i in range(8, 13):
                (parent / f"ic{i}").mkdir()
                (run / f"ic{i}").symlink_to(parent / f"ic{i}")
            marker = "G451_L12_EPOCH_VERIFIED l"
            (parent / "COMPLETE").write_text(marker + "\n")
            initial = dict(model="l", step=100, aexp=EPOCHS["epoch"])
            (parent / "summary.json").write_text(json.dumps(initial))
            (parent / "checkpoint.sha256").write_text("verified prior checkpoint\n")
            self.manifest(parent / "artifacts.sha256", [parent / "summary.json"], relative=parent)
            self.manifest(run / "inputs.sha256", [parent / "checkpoint.sha256"])
            transport = ["'hllc'", "1"]
            policy = dict(parent=str(parent), parent_job="100", parent_marker=marker,
                          input_number=1, output_number=2, scheduled_aout=EPOCHS["z71"],
                          start_step=100, start_aexp=EPOCHS["epoch"], hydro_transport=transport)
            (run / "policy.json").write_text(json.dumps(policy))
            self.assertEqual(restart_parent(run, "l", 12), (parent, transport))
            policy["start_step"] = 99
            (run / "policy.json").write_text(json.dumps(policy))
            with self.assertRaisesRegex(ValueError, "recorded initial checkpoint"):
                restart_parent(run, "l", 12)

    def test_z71_accepts_multiple_verified_l13_intermediate_snapshots(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            transport = ["'hllc'", "1"]
            prior = None
            stages = ("epoch", "z71-part", "z71-part", "z71")
            epochs = (EPOCHS["epoch"], .0125, .013, EPOCHS["z71"])
            for i, (stage, aexp) in enumerate(zip(stages, epochs, strict=True), start=1):
                run = root / f"g451_l13_{stage}_l_{100 + i}"
                run.mkdir()
                for level in range(8, 14):
                    ic = run / f"ic{level}"
                    if prior is None:
                        ic.mkdir()
                    else:
                        ic.symlink_to(prior / ic.name)
                marker = f"G451_L13_{stage.upper()}_VERIFIED l"
                (run / "COMPLETE").write_text(marker + "\n")
                snap = run / f"output_{i:05d}/data_{i:05d}.h5"
                snap.parent.mkdir()
                snap.write_text(f"checkpoint {i}\n")
                self.manifest(run / "checkpoint.sha256", [snap], relative=run)
                (run / "summary.json").write_text(json.dumps(dict(model="l", aexp=aexp, step=100*i)))
                if prior is not None:
                    policy = dict(parent=str(prior), parent_job=prior.name.rsplit("_", 1)[1],
                                  parent_marker=f"G451_L13_{stages[i-2].upper()}_VERIFIED l",
                                  input_number=i-1, output_number=i, scheduled_aout=aexp,
                                  start_step=100*(i-1), start_aexp=epochs[i-2], hydro_transport=transport)
                    (run / "policy.json").write_text(json.dumps(policy))
                    self.manifest(run / "inputs.sha256", [prior / "checkpoint.sha256"])
                self.manifest(run / "artifacts.sha256", [run / "summary.json"], relative=run)
                prior = run
            self.assertEqual(restart_parent(run, "l", 13), (root / "g451_l13_epoch_l_101", transport))
            self.assertEqual(verify_snapshot(run, marker, 4)[0], snap)
            policy["input_number"] = 2
            (run / "policy.json").write_text(json.dumps(policy))
            with self.assertRaisesRegex(ValueError, "different parent output"):
                restart_parent(run, "l", 13)

    def lcdm_builds(self, root):
        builds = root/"builds"
        pin = root/"g451_lcdm_restart.sha256"
        if not pin.exists():
            files = []
            for name in ("g451_capped_reader_l_1911552", "g451_live_reader_l_1897471"):
                dest = builds/name
                (dest/"source/bin").mkdir(parents=True)
                (dest/"artifacts.sha256").write_text(name)
                (dest/"source/bin/ramses_final3d").write_text(name)
                files.extend([dest/"artifacts.sha256", dest/"source/bin/ramses_final3d"])
            (dest/"COMPLETE").write_text("G451_LIVE_BUILT_l\n")
            self.manifest(pin, files, relative=builds)
            (root/"runs").mkdir()
        return pin

    def write_resolution_history(self, root, staged, level, labels):
        pin = self.lcdm_builds(root)
        runs = []
        for i, (stage, aexp) in enumerate(labels, start=1):
            binary = b"g451_live_reader_l_1897471" if runs else b"g451_capped_reader_l_1911552"
            run = self.write_run(root/"runs", f"g451_l{level}_{stage}_l_{level * 100 + i}", binary)
            for refinement in range(8, level + 1):
                ic = run / f"ic{refinement}"
                if i == 1 and refinement == 12 and level == 12:
                    ic.mkdir()
                    (ic / "ic_refmap").write_text("collapsed hierarchy")
                    (ic / "ic_velcx").symlink_to(staged / ic.name / "ic_velcx")
                else:
                    ic.symlink_to((runs[-1] if runs else staged) / ic.name)
            marker = f"G451_L{level}_{stage.upper()}_VERIFIED l"
            (run / "COMPLETE").write_text(marker + "\n")
            snap = run / f"output_{i:05d}/data_{i:05d}.h5"
            snap.parent.mkdir()
            snap.write_bytes(b"checkpoint fixture")
            self.manifest(run / "checkpoint.sha256", [snap], relative=run)
            (run / "summary.json").write_text(json.dumps(dict(model="l", aexp=aexp, step=100*i)))
            self.manifest(run / "artifacts.sha256", [run / "summary.json"], relative=run)
            if runs:
                parent = runs[-1]
                name, start = labels[i-2]
                transport = ["'llf'", "9"] if stage.startswith("z39") else ["'hllc'", "1"]
                policy = dict(parent=str(parent), parent_job=parent.name.rsplit("_", 1)[1],
                              parent_marker=f"G451_L{level}_{name.upper()}_VERIFIED l",
                              input_number=i-1, output_number=i, scheduled_aout=aexp,
                              start_step=100*(i-1), start_aexp=start, hydro_transport=transport)
                (run / "policy.json").write_text(json.dumps(policy))
                record = parent / "checkpoint.sha256"
            else:
                record = staged.parent / "artifacts.sha256"
            with (run / "inputs.sha256").open("a") as handle:
                handle.write(f"{digest(record)}  {record}\n")
                if runs:
                    (run/pin.name).write_bytes(pin.read_bytes())
                    handle.write(f"{digest(pin)}  {pin.name}\n")
            runs.append(run)
        return runs

    def test_z49_resolves_distinct_native_output_numbers(self):
        with TemporaryDirectory() as folder, chdir(folder):
            root = Path(folder)
            staged = root / "initial" / "l"
            staged.mkdir(parents=True)
            for level in range(8, 14):
                (staged / f"ic{level}").mkdir()
            (staged / "ic12/ic_refmap").write_text("full hierarchy")
            (staged / "ic12/ic_velcx").write_text("identical velocities")
            (staged.parent / "artifacts.sha256").write_text("verified stage")
            epoch, z71, z59, z49 = ((name, EPOCHS[name]) for name in ("epoch", "z71", "z59", "z49"))
            low = self.write_resolution_history(root, staged, 12, (epoch, z71, ("z49-part", .0195), z49))
            high = self.write_resolution_history(root, staged, 13,
                                                 (epoch, ("z71-part", .013), z71, z59, ("z49-part", .019), z49))
            checkpoints, shared, executable = comparison_inputs("l", low[-1], high[-1], staged, "z49")
            self.assertEqual([p.name for p, _ in checkpoints], ["data_00004.h5", "data_00006.h5"])
            self.assertEqual(shared, ["ic_velcx"])
            self.assertEqual(executable["l12_restarts"], [str(p) for p in low[1:]])
            self.assertEqual(executable["l13_restarts"], [str(p) for p in high[1:]])

            (low[2] / "ramses_final3d").write_bytes(b"wrong L12 binary on the intermediate leg")
            with self.assertRaisesRegex(ValueError, "differs from the build record"):
                comparison_inputs("l", low[-1], high[-1], staged, "z49")

    def test_z39_requires_the_transport_switch_on_both_resolution_paths(self):
        with TemporaryDirectory() as folder, chdir(folder):
            root = Path(folder)
            staged = root / "initial" / "l"
            staged.mkdir(parents=True)
            for level in range(8, 14):
                (staged / f"ic{level}").mkdir()
            (staged / "ic12/ic_refmap").write_text("full hierarchy")
            (staged / "ic12/ic_velcx").write_text("identical velocities")
            (staged.parent / "artifacts.sha256").write_text("verified stage")
            epoch, z71, z49, z39mid, z39 = ((name, EPOCHS[name]) for name in
                                           ("epoch", "z71", "z49", "z39-mid", "z39"))
            low = self.write_resolution_history(root, staged, 12, (epoch, z71, z49, ("z39-part", .023), z39))
            high = self.write_resolution_history(root, staged, 13,
                                                 (epoch, ("z71-part", .013), z71, z49, z39mid, z39))
            checkpoints, _, _ = comparison_inputs("l", low[-1], high[-1], staged, "z39")
            self.assertEqual([p.name for p, _ in checkpoints], ["data_00005.h5", "data_00006.h5"])

            policy_path = high[-2] / "policy.json"
            wrong_policy = json.loads(policy_path.read_text())
            wrong_policy["hydro_transport"] = ["'hllc'", "1"]
            policy_path.write_text(json.dumps(wrong_policy))
            with self.assertRaisesRegex(ValueError, "Unexpected z39 hydro transport"):
                comparison_inputs("l", low[-1], high[-1], staged, "z39")

    def test_both_lcdm_resolutions_need_the_recorded_reader_after_initialization(self):
        with TemporaryDirectory() as folder:
            runs = Path(folder)/"runs"
            pin = self.lcdm_builds(Path(folder))
            files = [Path(folder)/"builds"/s.split()[1] for s in pin.read_text().splitlines()]
            first = [self.write_run(runs, k, files[1].read_bytes()) for k in ("l12","l13")]
            initial = verify_executables("l", *first)
            def arm(name):
                run = self.write_run(runs, name, files[3].read_bytes())
                (run/pin.name).write_bytes(pin.read_bytes())
                self.manifest(run/"inputs.sha256", [run/"ramses_final3d",run/pin.name], relative=run)
                return run
            low, high, later = map(arm, ("low", "high", "later"))
            def check():
                return verify_restart_executables("l", low, high, initial, lcdm_pin=pin, later=(later,))
            self.assertEqual(check()["mode"], "lcdm_common_hdf5_reader")
            (later/pin.name).write_text("wrong pin")
            with self.assertRaisesRegex(ValueError, "differs from the build record"):
                check()
            (later/pin.name).write_bytes(pin.read_bytes())
            for run in (low, high, later):
                for binary in (files[1].read_bytes(), b"unknown"):
                    (run/"ramses_final3d").write_bytes(binary)
                    self.manifest(run/"inputs.sha256", [run/"ramses_final3d",run/pin.name], relative=run)
                    with self.assertRaisesRegex(ValueError, "Unverified LCDM"):
                        check()
                (run/"ramses_final3d").write_bytes(files[3].read_bytes())
                self.manifest(run/"inputs.sha256", [run/"ramses_final3d",run/pin.name], relative=run)
            self.assertEqual(check()["proof_sha256"], digest(pin))

    def test_z71_cooling_relink_must_match_the_verified_pair_of_binaries(self):
        self.check_qumond_relink("cooling", 1915893, "pin")

    def test_z71_birth_sync_relink_must_match_the_verified_pair_of_binaries(self):
        self.check_qumond_relink("birth_sync", 1916390, "birth_sync_pin")

    def check_qumond_relink(self, variant, job, pin_arg):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            runs = root / "runs"
            runs.mkdir()
            low = self.write_run(runs, "low", b"original L12")
            replacement = f"verified {variant} L13".encode()
            high = self.write_run(runs, "high", replacement)
            builds = root / "builds"
            original = builds / "g451_l13_initial_q_7"
            release = builds / f"g451_l13_q_{variant}_{job}"
            original.mkdir(parents=True)
            release.mkdir()
            (original / "artifacts.sha256").write_text("original build record\n")
            (original / "ramses_final3d").write_text("original L13")
            (release / "ramses_final3d").write_bytes((high / "ramses_final3d").read_bytes())
            self.manifest(release / "baseline.sha256", [original / "ramses_final3d"], relative=original)
            self.manifest(release / "parents.sha256", [original / "artifacts.sha256"])
            (release / "COMPLETE").write_text(f"G451_L13_Q_{variant.upper()}_BINARY_VERIFIED\n")
            (release / "verification.json").write_text("{}\n")
            pin = root / f"{variant}_pin.sha256"
            self.manifest(pin, [release / name for name in (
                "COMPLETE", "ramses_final3d", "baseline.sha256", "verification.json", "parents.sha256",
            )], relative=release)
            proof = high / f"{variant}_binary.sha256"
            proof.write_bytes(pin.read_bytes())
            self.manifest(high / "inputs.sha256",
                          [high / "ramses_final3d", proof], relative=high)
            initial = dict(mode="qumond_initial_amr_balance_relink", build=str(original),
                           build_manifest_sha256=digest(original / "artifacts.sha256"),
                           sha256=dict(l12=digest(low / "ramses_final3d"), l13=digest(original / "ramses_final3d")))
            options = {pin_arg: pin}
            result = verify_restart_executables("q", low, high, initial, **options)
            self.assertEqual(result["mode"], f"qumond_{variant}_relink")
            self.assertEqual(result[variant]["proof_sha256"], digest(pin))
            later = self.write_run(runs, "later", replacement)
            verified = verify_restart_executables("q", low, high, initial, later=(later,), **options)
            self.assertEqual(result["sha256"], verified["sha256"])
            (later / "ramses_final3d").write_text("unrecorded later binary")
            with self.assertRaisesRegex(ValueError, "differs from the build record"):
                verify_restart_executables("q", low, high, initial, later=(later,), **options)
            (high / "ramses_final3d").write_text("different L13 binary")
            self.manifest(high / "inputs.sha256",
                          [high / "ramses_final3d", proof], relative=high)
            with self.assertRaisesRegex(ValueError, "two recorded binaries"):
                verify_restart_executables("q", low, high, initial, **options)

    def test_balance_marker_must_precede_the_first_evolution_step(self):
        with TemporaryDirectory() as folder:
            run = Path(folder)
            log = run / "rank_0.log"
            log.write_text(" RAR_QUMOND_EVOLVE_BEGIN_V1 0\n RAR_GRAFIC_INIT_BALANCE_V1\n")
            self.assertEqual(initial_balance_marker(run), 0)
            log.write_text(" RAR_GRAFIC_INIT_BALANCE_V1\n RAR_QUMOND_EVOLVE_BEGIN_V1 0\n")
            self.assertEqual(initial_balance_marker(run), 1)
            log.write_text(" RAR_GRAFIC_INIT_BALANCE_V1\n")
            with self.assertRaisesRegex(ValueError, "Missing QUMOND evolution marker"):
                initial_balance_marker(run)


if __name__ == "__main__":
    unittest.main()
