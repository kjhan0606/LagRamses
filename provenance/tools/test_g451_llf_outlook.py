"""Synthetic scheduling and manifest checks. No calls to Slurm."""
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from g451_llf_outlook import completed_lcdm, sensitivity, Z49
from g451_time_outlook import EPOCHS


class TestForecast(unittest.TestCase):
    def test_pilot(self):
        data = sensitivity()
        low = data["llf_reference"]
        self.assertIn("probe", low["l"]["source"])
        self.assertEqual(low["q"]["seconds"], 22855)
        self.assertAlmostEqual(low["q"]["speedup"], 405.8073076923077/115.11923076923077)
        self.assertAlmostEqual(low["l"]["seconds"]*low["l"]["speedup"], 248*225.85)
        self.assertEqual(data["basis"], "pilot_estimate_only")

    def test_synchronized(self):
        jobs = {m: dict(job_id=j, state="COMPLETED", exit_code="0:0", elapsed_seconds=seconds)
                for m,j,seconds in (("l","1915476",39294), ("q","1915477",27250))}
        jobs["analysis"] = dict(state="COMPLETED", exit_code="0:0")
        status = dict(group=451, initial_level=13, stage="first_common_snapshot", status="verified",
                      verified=True, aexp=EPOCHS["epoch"], models={m:dict(forecast={}) for m in "lq"}, jobs=jobs)
        data = sensitivity(status, 30000)
        self.assertEqual(data["basis"], "measured_first_allocations")
        leg = data["llf_z39"]["ideal"]
        self.assertAlmostEqual(leg["paired_hours"]*3600,40265+54716+62985+4*30000)
        self.assertAlmostEqual(leg["leg_hours"]["q"]*3600,4*22855)
        self.assertIn("completed", data["llf_reference"]["l"]["source"])
        self.assertAlmostEqual(leg["paired_hours"]-leg["paired_change_hours"],
                               data["replay_of_l12_costs"]["z39"]["paired_hours"])
        status["verified"] = False
        with self.assertRaises(ValueError):
            sensitivity(status, 30000)

    def test_native_reader(self):
        with TemporaryDirectory() as tmp:
            run = Path(tmp)/"g451_z39_l_1913267"
            run.mkdir()
            (run/"COMPLETE").write_text("G451_Z39_VERIFIED l")
            bill = run/"bill"
            bill.write_text("JobIDRaw|State|ExitCode|ElapsedRaw|AllocCPUS\n1913267|COMPLETED|0:0|17900|32\n")
            policy = dict(route="llf32", hydro_transport="llf_sonic_minmod", start_step=772,
                          reader_ranks=32, start_aexp=Z49, nstepmax=1284)
            with (run/"artifacts.sha256").open("w") as manifest:
                for name, item in (("policy.json",policy),("summary.json",dict(step=1020,aexp=.025,model="l"))):
                    b = json.dumps(item).encode()
                    (run/name).write_bytes(b)
                    print(hashlib.sha256(b).hexdigest(), name, sep="  ", file=manifest)
            self.assertEqual(completed_lcdm(run, bill),17900)
            (run/"summary.json").write_text("{}")
            with self.assertRaisesRegex(ValueError,"Unsealed"):
                completed_lcdm(run, bill)
