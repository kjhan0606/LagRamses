"""Use the archived z24 submission with artificial logs in an isolated directory."""
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from g451_l12_restart_status import projection
from g451_pair_status import inputs, sample
from test_g451_live_mesh import sample as mesh_record
from test_g451_z29_status import NOW, checksum


ARCHIVE = Path(__file__).resolve().parents[1]/"results/g451_pair_update_1924292/forward"


class PairStatus(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.plan = json.loads((ARCHIVE/"plan.json").read_text())
        self.bills = []
        self.runs = {}
        for m,job,n in (("l","1927798",32),("q","1927799",64)):
            self.bills.append(dict(JobIDRaw=job,JobName=f"rar-g451-z24-{m}",State="PENDING",
                                   ElapsedRaw="1100",AllocCPUS=str(n),TimelimitRaw="420",ExitCode="0:0"))
            run = self.runs[m] = self.base/f"g451_z24_{m}_{job}"
            run.mkdir()
            shutil.copy(ARCHIVE/m/"effective.nml",run)
            p = self.plan["models"][m]["policy"]
            (run/"policy.json").write_text(json.dumps(p))

    def test_running_and_short_wall(self):
        for m,bill in zip(("l","q"),self.bills):
            p = self.plan["models"][m]["policy"]
            (self.runs[m]/"rank_0.log").write_bytes(b"".join(
                mesh_record(m,p["start_step"]+i,13,0,expansion=1/30+.00005*i,elapsed=80*i)
                for i in range(1,14)))
            bill["State"]="RUNNING"
        r = sample(self.base,ARCHIVE,self.bills,NOW)
        self.assertEqual(r["pair_analysis"],"1927800")
        self.assertEqual(set(r["pair"]["projected_epoch_kst"]),{4,12})
        self.bills[1]["TimelimitRaw"]="19"
        r = sample(self.base,ARCHIVE,self.bills,NOW)
        self.assertEqual(r["models"]["q"]["at_risk"],[4,12])
        self.assertEqual(r["pair"]["phase"],"no_joint_forecast")

    def test_completed(self):
        for m,bill in zip(("l","q"),self.bills):
            run = self.runs[m]
            out = run/"output_00007"
            out.mkdir()
            p = self.plan["models"][m]["policy"]
            end = p["start_step"]+100
            (out/"COMPLETE").write_text("00007")
            (out/"info_00007.txt").write_text(f"nstep_coarse={end}\naexp=0.04\nncpu={p['reader_ranks']}\n")
            (out/"data_00007.h5").write_bytes(b"test")
            (run/"summary.json").write_text(json.dumps(dict(model=m,step=end,aexp=.04,
                checkpoint_bytes=4,cumulative_births=3,active_stars=2,sinks=1,peak_tagged_hydrogen_cm3=2)))
            checksum(run,["output_00007/"+f for f in ("COMPLETE","data_00007.h5","info_00007.txt")],"checkpoint.sha256")
            checksum(run,["policy.json","summary.json","checkpoint.sha256"],"artifacts.sha256")
            (run/"COMPLETE").write_text(f"G451_Z24_VERIFIED {m}")
            bill["State"]="COMPLETED"
        r = sample(self.base,ARCHIVE,self.bills,NOW)
        self.assertEqual(r["pair"]["phase"],"both_writer_receipts_checked")
        self.assertEqual(r["models"]["l"]["checkpoint"]["cumulative_births"],3)
        (self.runs["q"]/"FAILED").touch()
        self.assertEqual(sample(self.base,ARCHIVE,self.bills,NOW)["pair"]["phase"],"no_joint_forecast")

    def test_cap_and_manifest(self):
        rows=[dict(a=.09,step=1600,run_s=100)]
        r=projection("l",rows,3600,NOW,1000,.08,.1,100,cap=1024)
        self.assertEqual(r["remaining_step_budget"],424)
        with self.assertRaises(ValueError):
            projection("l",rows,3600,NOW,1000,.08,.1,100,cap=512)
        copy=shutil.copytree(ARCHIVE,self.base/"archive")
        (copy/"q/effective.nml").write_text("invalid")
        with self.assertRaisesRegex(ValueError,"invalid submission"):
            inputs(copy)
