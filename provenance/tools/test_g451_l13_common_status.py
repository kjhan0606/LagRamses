"""Check the proper-velocity census that the first G451 status job publishes."""

import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from g451_l13_common_status import status
from g451_l13_history import EPOCHS
from ramses_snapshot_units import M_PER_KPC


class CommonSnapshotStatusTests(unittest.TestCase):
    def sealed_writer(self, base, model, job):
        run = base / f"runs/g451_l13_epoch_{model}_{job}"
        output = run / "output_00001"
        output.mkdir(parents=True)
        epoch = EPOCHS["epoch"]
        (output / "COMPLETE").write_text("DONE\n")
        snapshot = output / "data_00001.h5"
        snapshot.write_bytes(b"fixture")
        (output / "info_00001.txt").write_text(
            f"aexp={epoch}\nH0=67.36\nomega_m=.315\nomega_l=.685\nomega_k=0\nnstep_coarse=160\n")
        (run / "COMPLETE").write_text(f"G451_L13_EPOCH_VERIFIED {model}\n")
        (run / "summary.json").write_text(json.dumps(
            dict(model=model, aexp=epoch, step=160, active_stars=0, sinks=0, checkpoint_bytes=snapshot.stat().st_size)))
        for manifest, entries in (("checkpoint.sha256", ["output_00001/" + name for name in
                                   ("COMPLETE", "data_00001.h5", "info_00001.txt")]),
                                  ("artifacts.sha256", ["summary.json", "checkpoint.sha256"])):
            (run / manifest).write_text("".join(
                f"{hashlib.sha256((run / name).read_bytes()).hexdigest()}  {name}\n" for name in entries))
        return run

    def recovery_accounting(self, base, states):
        accounting = base / "accounting.psv"
        accounting.write_text("JobIDRaw|JobName|State|Start|End|ExitCode|ElapsedRaw\n" + "".join(
            f"{job}|rar-g451-l13-{role}|{state}|2027-01-01T01:00:00|2027-01-01T01:30:00|0:0|1800\n"
            for job, role, state in zip((101, 102, 103), ("epoch-l", "epoch-q", "first-report"), states, strict=True)))
        return accounting

    def test_only_sealed_writers_can_be_reused_after_report_node_failure(self):
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            left = self.sealed_writer(base, "l", 101)
            self.sealed_writer(base, "q", 102)
            accounting = self.recovery_accounting(base, ["COMPLETED", "COMPLETED", "NODE_FAIL"])
            record = status(base, "101", "102", "103", accounting)
            self.assertFalse(record["verified"])
            self.assertTrue(record["recovery"]["retry_read_only_report"])
            self.assertEqual(record["recovery"]["report_retry_resources"],
                             dict(memory="12G", walltime="00:30:00"))
            self.assertEqual(record["recovery"]["snapshots"]["l"]["step"], 160)
            self.assertNotIn(str(base), json.dumps(record))
            (left / "output_00001/data_00001.h5").write_bytes(b"changed size")
            record = status(base, "101", "102", "103", accounting)
            self.assertFalse(record["recovery"]["retry_read_only_report"])
            self.assertEqual(record["recovery"]["snapshots"]["l"]["status"], "writer_metadata_unverified")
            self.assertEqual(record["recovery"]["snapshots"]["q"]["status"], "sealed_writer_output")

    def test_report_resource_retry_uses_the_matching_limit_once(self):
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            self.sealed_writer(base, "l", 101)
            self.sealed_writer(base, "q", 102)
            for failure, resources in (
                ("TIMEOUT", dict(memory="12G", walltime="01:00:00")),
                ("OUT_OF_MEMORY", dict(memory="24G", walltime="00:30:00")),
            ):
                with self.subTest(failure=failure):
                    accounting = self.recovery_accounting(base, ["COMPLETED", "COMPLETED", failure])
                    recovery = status(base, "101", "102", "103", accounting)["recovery"]
                    self.assertTrue(recovery["retry_read_only_report"])
                    self.assertEqual(recovery["report_retry_resources"], resources)
                    exhausted = status(base, "101", "102", "103", accounting, retry_used=True)["recovery"]
                    self.assertTrue(exhausted["report_retry_exhausted"])
                    self.assertFalse(exhausted["retry_read_only_report"])
                    self.assertNotIn("report_retry_resources", exhausted)

    def test_one_writer_failure_or_report_cancellation_does_not_retry_the_report(self):
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            self.sealed_writer(base, "l", 101)
            accounting = self.recovery_accounting(base, ["COMPLETED", "NODE_FAIL", "CANCELLED"])
            record = status(base, "101", "102", "103", accounting)
            self.assertEqual(record["recovery"]["snapshots"]["l"]["status"], "sealed_writer_output")
            self.assertEqual(record["recovery"]["snapshots"]["q"]["state"], "NODE_FAIL")
            self.assertFalse(record["recovery"]["retry_read_only_report"])
            self.sealed_writer(base, "q", 102)
            for failure in ("CANCELLED", "FAILED"):
                with self.subTest(failure=failure):
                    self.recovery_accounting(base, ["COMPLETED", "COMPLETED", failure])
                    record = status(base, "101", "102", "103", accounting)
                    self.assertFalse(record["recovery"]["retry_read_only_report"])

    def test_read_only_replay_replaces_peculiar_radial_selection(self):
        aexp = EPOCHS["epoch"]
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            source = base / "analysis/g451_l13_report_first_103"
            source.mkdir(parents=True)
            models, manifests, snapshots = {}, [], []
            for m, job, omega in (("l", 101, .315), ("q", 102, .0493)):
                run = base / f"runs/g451_l13_epoch_{m}_{job}"
                out = run / "output_00001"
                out.mkdir(parents=True)
                info = out / "info_00001.txt"
                info.write_text(f"aexp={aexp}\nH0=67.36\nomega_m={omega}\n"
                                f"omega_l={1-omega}\nomega_k=0\nnstep_coarse=160\n")
                manifest = run / "checkpoint.sha256"
                manifest.write_text(f"{hashlib.sha256(info.read_bytes()).hexdigest()}  {info.relative_to(run)}\n")
                manifests.append(f"{hashlib.sha256(manifest.read_bytes()).hexdigest()}  {manifest}\n")
                snapshot = out / "data_00001.h5"
                snapshots.append(str(snapshot))
                radial = -1. if m == "l" else .5
                peculiar_force = 1.e-10 if m == "l" else -1.e-13
                rings = [dict(r_kpc=r, max_cell_kpc=.1, vr_kms=radial, vr_rms_kms=abs(radial),
                              vphi_kms=3., sigma_phi_kms=0., centre_hits=int(m == "q" and r == 4.),
                              inward_m_s2=peculiar_force, distinct_cells=64) for r in (1., 2., 4.)]
                window = dict(step_s=10., steps=100, hours=1000/3600)
                models[m] = dict(checkpoint=str(snapshot), measured_clock=dict(job=job),
                                 region=dict(active_stars=0, births=0, step=160, aexp=aexp),
                                 sinks=0, stellar_aperture=dict(radius_proper_kpc=2., positive_mass_stars=0),
                                 gas_streaming=dict(status="measured", selections=dict(tag="tag"),
                                                    profiles=dict(tag=dict(rings=rings))),
                                 forecast={target: dict(windows={"4": window, "12": window})
                                           for target in ("z49_reference", "z39")})
            (source / "COMPLETE").write_text("G451_L13_REPORT_VERIFIED first\n")
            (source / "parents.sha256").write_text("".join(manifests))
            (source / "snapshots.txt").write_text("\n".join(snapshots) + "\n")
            (source / "report.json").write_text(json.dumps(dict(
                stage="first", aexp=aexp, models=models, common_tagged_streaming_samples_proper_kpc=[[1., 2.]])))
            (source / "artifacts.sha256").write_text("".join(
                f"{hashlib.sha256((source / name).read_bytes()).hexdigest()}  {name}\n"
                for name in ("report.json", "parents.sha256", "snapshots.txt")))
            accounting = base / "accounting.psv"
            accounting.write_text("JobIDRaw|JobName|State|Start|End|ExitCode|ElapsedRaw\n" + "".join(
                f"{job}|rar-g451-l13-{name}|COMPLETED|2027-01-01T01:00:00|2027-01-01T01:30:00|0:0|1800\n"
                for job, name in ((101, "epoch-l"), (102, "epoch-q"), (103, "first-report"))))

            result = status(base, "101", "102", "103", accounting)
            self.assertTrue(result["verified"])
            self.assertEqual(result["common_tagged_streaming_samples_proper_kpc"], [])
            self.assertEqual(result["common_resolved_gas_radii_proper_kpc"], [1., 2.])
            for m, omega, radial, peculiar in (("l", .315, -1., 1.e-10), ("q", .0493, .5, -1.e-13)):
                streaming = result["models"][m]["gas_streaming"]
                h = .06736 * (omega / aexp**3 + 1. - omega)**.5
                radius = 2.
                background = radius * 67.36**2 * (omega / (2*aexp**3) - (1. - omega)) / M_PER_KPC
                hubble_acceleration = (1000. * h)**2 * radius / M_PER_KPC
                sample = streaming["samples"][1]
                self.assertEqual(streaming["radial_velocity_frame"], "proper")
                self.assertAlmostEqual(streaming["hubble_kms_per_kpc"], h)
                self.assertAlmostEqual(sample["vr_rms_kms"], radius * h + radial)
                self.assertEqual(sample["vr_rms_peculiar_kms"], abs(radial))
                self.assertAlmostEqual(sample["vr_mean_proper_over_hubble"], 1. + radial / (radius * h))
                self.assertEqual(sample["vphi_kms"], 3.)
                self.assertEqual(sample["inward_m_s2"], peculiar)
                self.assertAlmostEqual(sample["background_inward_m_s2"] / background, 1.)
                self.assertAlmostEqual(sample["relative_gravity_inward_m_s2"] / (peculiar + background), 1.)
                self.assertAlmostEqual(sample["relative_gravity_inward_over_H2R"],
                                       (peculiar + background) / hubble_acceleration)
            q_sample = result["models"]["q"]["gas_streaming"]["samples"][1]
            self.assertIsNone(q_sample["force_equivalent_speed_kms"])
            self.assertGreater(q_sample["relative_gravity_inward_m_s2"], 0.)
            info.write_text(info.read_text().replace("67.36", "77.36"))
            with self.assertRaisesRegex(ValueError, "checkpoint header failed checksum"):
                status(base, "101", "102", "103", accounting)


if __name__ == "__main__":
    unittest.main()
