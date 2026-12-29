"""Check G451 resource guards without launching RAMSES."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from g451_resources import eligible, JOBS, peak, read_accounting, verify_parent


class TestMemory(unittest.TestCase):
    def setUp(self):
        self.state = dict(model="l",aexp=1/40,particles=51043042,active_stars=0,
                          cumulative_births=0,sinks=0,leaves=52667756)
        self.data = read_accounting("rss.psv")

    def test_actual_runs(self):
        for m,n in (("l",3),("q",4)):
            record = peak(self.data,m,JOBS[m][:n])
            self.assertGreater(record["maximum_GiB"],0)

    def test_rss_and_inventory(self):
        self.assertTrue(eligible(7,self.state))
        self.assertFalse(eligible(7.01,self.state))
        for key in ("active_stars","cumulative_births","sinks"):
            self.assertFalse(eligible(5,dict(self.state,**{key:1})))
        self.assertFalse(eligible(5,dict(self.state,model="q")))

    def test_missing_or_bad_sample(self):
        for field,value in (("NTasks","7"),("State","FAILED"),("ExitCode","1:0"),
                            ("MaxRSS",""),("MaxRSS","5G"),("MaxRSS","0K")):
            with patch.dict(self.data["1804770.0"],{field:value}):
                with self.assertRaises(ValueError):
                    peak(self.data,"l",[1804770])

    def test_example_parent(self):
        # Dummy future rows only exercise the guard. Never write them to accounting.
        for job in JOBS["l"][-2:]:
            for suffix in ("",".0"):
                key = str(job)+suffix
                self.data[key] = dict(self.data["1804770"+suffix],JobID=key)
        with tempfile.TemporaryDirectory() as d:
            parent = Path(d)/"g451_z39_l_1804895"
            parent.mkdir()
            (parent/"ramses_final3d").symlink_to(
                "/gpfs/kjhan/RAR_QUMOND/runs/g451_extend_l_1804770/ramses_final3d")
            s = parent/"summary.json"
            s.write_text(json.dumps(self.state))
            self.assertEqual(verify_parent(parent,self.data)["GiB_per_rank"],16)
            s.write_text(json.dumps(dict(self.state,aexp=.024)))
            with self.assertRaises(ValueError):
                verify_parent(parent,self.data)
            s.write_text(json.dumps(self.state))
            self.data["1804895.0"]["MaxRSS"]="9000000K"
            with self.assertRaises(ValueError):
                verify_parent(parent,self.data)


if __name__=="__main__":
    unittest.main()
