from datetime import datetime
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from g451_l12_restart_status import JOBS, progress, status
from g451_l13_live_status import native_rows


NOW = datetime.fromisoformat("2027-01-02T02:00:00+09:00")


class LiveRestart(unittest.TestCase):
    def test_clipped_and_unpaired_log_records(self):
        with TemporaryDirectory() as tmp:
            f = Path(tmp)/"rank_0.log"
            f.write_bytes(b"RAR_GLOBAL_INVENTORY_V1after_cooling 772 0.02002515617145608\n"
                          b" Total running time:   115.2600     s\n"
                          b"RAR_GLOBAL_INVENTORY_V1after_cooling 773 0.02004314695366808\n"
                          b" Total running time:   186.4500     s")
            rows = native_rows(f, "l")
            self.assertEqual(len(rows),1)
            self.assertFalse(progress("l",rows,500,NOW)["windows"])
            with f.open("ab") as out:
                out.write(b"\nRAR_GLOBAL_INVENTORY_V1after_cooling 774 .020065\n")
            r = progress("l",native_rows(f,"l"),500,NOW)
            self.assertEqual(r["completed"], 2)
            self.assertAlmostEqual(r["windows"][1]["seconds_per_update"],71.19)
            self.assertLess(r["windows"][1]["minimum_wall_margin_s"],0)

    def test_independent_windows_and_endpoint(self):
        rows = [dict(step=773+i, a=.02003*math.exp(i*.0009),
                     run_s=400+70*i+10*max(0,i-8)) for i in range(13)]
        r = progress("l",rows,36000,NOW)
        self.assertEqual(r["windows"][4]["seconds_per_update"],80)
        self.assertLess(r["windows"][12]["seconds_per_update"],80)
        self.assertEqual(r["windows"][12]["updates_left"],r["windows"][4]["updates_left"])
        rows.append(dict(step=786,a=.02500000000000004,run_s=1500))
        self.assertEqual(progress("l",rows,100,NOW)["phase"],"target_clock_seen")

    def test_unlogged_time(self):
        rows = [dict(step=773+i, a=.02003*math.exp(i*.0009),run_s=110+i*70) for i in range(5)]
        w = progress("l",rows,35500,NOW,500)["windows"][4]
        lo, hi = w["remaining_hours"]
        self.assertAlmostEqual((hi-lo)*3600,110)
        self.assertEqual(w["updates_left"]*70,round(3600*hi))

    def test_q_clock_and_step_limit(self):
        rows = [dict(step=1289+i, a=.029+i*.0001, run_s=7560+i*143) for i in range(2)]
        w = progress("q",rows,30000,NOW)["windows"][1]
        self.assertEqual(w["seconds_per_update"],143)
        self.assertLess(w["step_margin"],0)
        with self.assertRaises(ValueError):
            progress("l",rows,30000,NOW)

    def test_pending_or_failed(self):
        job, name, *_ = JOBS["l"]
        for state in ("PENDING","FAILED","CANCELLED by 100","COMPLETED"):
            bill = dict(JobName=name,JobIDRaw=job,State=state,ElapsedRaw="0",ExitCode="0:0")
            with TemporaryDirectory() as d:
                row = status(Path(d),"l",{job:bill},NOW)
            self.assertNotIn("windows",row)
            self.assertFalse(row.get("has_verified_marker",False))

    def test_wrong_job_or_inputs(self):
        job, name, *_ = JOBS["l"]
        bill = dict(JobName="other",JobIDRaw=job,State="RUNNING",ElapsedRaw="300",
                    AllocCPUS="32",TimelimitRaw="600")
        with TemporaryDirectory() as d:
            with self.assertRaises(ValueError):
                status(Path(d),"l",{job:bill},NOW)
            bill["JobName"] = name
            self.assertEqual(status(Path(d),"l",{job:bill},NOW)["phase"],"awaiting_log")
            folder = Path(d)/f"g451_z39_l_{job}"
            folder.mkdir()
            for file in ("effective.nml","policy.json","rank_0.log"):
                (folder/file).write_text("{}")
            with self.assertRaisesRegex(ValueError,"deck"):
                status(Path(d),"l",{job:bill},NOW)


if __name__ == "__main__":
    unittest.main()
