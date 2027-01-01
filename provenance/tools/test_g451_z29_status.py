from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from test_g451_live_mesh import sample as mesh_record
from g451_z29_status import KST, WRITERS, paired_eta, receipt, sample
from g451_l12_restart_status import JOBS, status


NOW = datetime(2027, 1, 2, 8, tzinfo=KST)


def accounting(model, state):
    job, name, _, ranks, *_ = WRITERS[model]
    return dict(JobName=name, JobIDRaw=job, State=state, ElapsedRaw="600",
                AllocCPUS=str(ranks), TimelimitRaw="600", ExitCode="0:0")


def checksum(folder, files, dest):
    text = "".join(sha256((folder/f).read_bytes()).hexdigest()+"  "+f+"\n" for f in files)
    (folder/dest).write_text(text)


def fixture(base, model):
    job, name, z, ranks, start, initial, _ = WRITERS[model]
    run = base/f"g451_z29_{model}_{job}"
    out = run/"output_00006"
    out.mkdir(parents=True)
    (run/"effective.nml").write_text("test")
    (run/"policy.json").write_text(json.dumps(dict(
        start_step=start, start_aexp=initial, reader_ranks=ranks, nstepmax=start+512,
        hydro_transport="llf_sonic_minmod", scheduled_aout=1/30, model=model, output_number=6)))
    (run/"summary.json").write_text(json.dumps(dict(model=model, step=start+200, aexp=1/30,
        active_stars=1, cumulative_births=2, sinks=0, peak_tagged_hydrogen_cm3=.01, checkpoint_bytes=4)))
    (out/"info_00006.txt").write_text(f" nstep_coarse= {start+200}\n aexp = 0.333333333333333E-01\n ncpu= {ranks}\n")
    (out/"COMPLETE").write_text("00006\n")
    (out/"data_00006.h5").write_bytes(b"test")
    checksum(run, ["output_00006/"+n for n in ("COMPLETE", "info_00006.txt", "data_00006.h5")], "checkpoint.sha256")
    checksum(run, ["checkpoint.sha256", "policy.json", "summary.json"], "artifacts.sha256")
    (run/"COMPLETE").write_text(f"G451_Z29_VERIFIED {model}\n")
    return run, (job, name, z, ranks, start, initial, sha256(b"test").hexdigest())


class PairedWriters(unittest.TestCase):
    def test_pending_lambda_and_completed_without_receipt(self):
        bills = [accounting("l","PENDING"), accounting("q","COMPLETED")]
        with TemporaryDirectory() as d:
            r = sample(Path(d), bills, NOW)
            self.assertEqual(r["pair"]["phase"], "no_joint_forecast")
            self.assertFalse(r["q"]["has_verified_marker"])
            bills[0]["JobIDRaw"] = JOBS["l"][0]
            with self.assertRaises(ValueError):
                sample(Path(d), bills, NOW)

    def test_lambda_uses_new_start_and_target(self):
        bill = accounting("l", "RUNNING")
        with TemporaryDirectory() as d:
            run, spec = fixture(Path(d), "l")
            (run/"rank_0.log").write_bytes(b"".join(
                mesh_record("l", 1021+i, 13, 0, expansion=.0251+.0001*i, elapsed=100+80*i)
                for i in range(5)))
            r = status(Path(d), "l", {spec[0]:bill}, NOW, jobs={"l":spec})
            self.assertEqual((r["completed"],r["target_z"]), (5,29))
            self.assertAlmostEqual(r["windows"][4]["seconds_per_update"], 80)
            self.assertGreater(r["windows"][4]["updates_left"], 0)

    def test_later_solver_and_missing_margin(self):
        def leg(t):
            return dict(phase="evolving",windows={4:dict(
                projected_epoch_kst=[t,t], minimum_wall_margin_s=500,step_margin=80)})
        l,q = leg("12:50"),leg("10:25")
        self.assertEqual(paired_eta([l,q])["projected_epoch_kst"][4], ["12:50"]*2)
        self.assertEqual(paired_eta([l,dict(checkpoint=True)])["projected_epoch_kst"][4], ["12:50"]*2)
        q["windows"][4]["step_margin"] = -1
        self.assertEqual(paired_eta([l,q])["phase"], "no_joint_forecast")
        self.assertEqual(paired_eta([dict(checkpoint=True)]*2)["phase"], "both_writer_receipts_checked")

    def test_receipt_and_unequal_dump_size(self):
        with TemporaryDirectory() as d:
            for model in WRITERS:
                run, spec = fixture(Path(d), model)
                self.assertEqual(receipt(run, model, spec)["active_stars"], 1)
                (run/"output_00006/data_00006.h5").write_bytes(b"")
                with self.assertRaises(ValueError):
                    receipt(run, model, spec)

    def test_tampered_summary_or_header(self):
        for f in ("summary.json", "output_00006/info_00006.txt", "checkpoint.sha256"):
            with TemporaryDirectory() as d:
                run, spec = fixture(Path(d), "l")
                (run/f).write_text("invalid")
                with self.assertRaisesRegex(ValueError, "Changed record"):
                    receipt(run, "l", spec)


if __name__ == "__main__":
    unittest.main()
