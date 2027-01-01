"""Check the proper-velocity census that the first G451 status job publishes."""

import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from g451_l13_common_status import status
from g451_l13_history import EPOCHS


class CommonSnapshotStatusTests(unittest.TestCase):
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
                rings = [dict(r_kpc=r, max_cell_kpc=.1, vr_kms=0., vr_rms_kms=0., vphi_kms=3.,
                              sigma_phi_kms=0., centre_hits=0, inward_m_s2=1.e-10,
                              distinct_cells=64) for r in (1., 2.)]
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
            for m, omega in (("l", .315), ("q", .0493)):
                streaming = result["models"][m]["gas_streaming"]
                expected = .06736 * (omega / aexp**3 + 1. - omega)**.5
                self.assertEqual(streaming["radial_velocity_frame"], "proper")
                self.assertAlmostEqual(streaming["hubble_kms_per_kpc"], expected)
                self.assertAlmostEqual(streaming["samples"][1]["vr_rms_kms"], 2. * expected)
                self.assertEqual(streaming["samples"][1]["vr_rms_peculiar_kms"], 0.)
                self.assertEqual(streaming["samples"][1]["vphi_kms"], 3.)
            info.write_text(info.read_text().replace("67.36", "77.36"))
            with self.assertRaisesRegex(ValueError, "checkpoint header failed checksum"):
                status(base, "101", "102", "103", accounting)


if __name__ == "__main__":
    unittest.main()
