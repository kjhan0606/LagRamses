import copy
import gzip
import json
from pathlib import Path
import tempfile
import unittest

from lcdm_g434_metal_pair import clocks, inventory, report

BASE = Path(__file__).resolve().parents[1]/"results/lcdm_g434_enclosing_z99_1746560/reader_1746923"


def log(metal):
    gas = [1.,0.,0.,0.,2.,1.e-50 if metal else .1]+[0.]*11+[.1 if metal else 0.]
    def record(label):
        return ("RAR_GLOBAL_INVENTORY_V1"+label+" 0 .01 18\n"+
                " ".join(map(str,gas+[50]+[0]*11))+"\n")
    before = record("before_cooling")
    gas[4] += .25
    return before+record("after_cooling")


class PairTest(unittest.TestCase):
    def test_mask_in_metal_slot(self):
        with self.assertRaises(ValueError):
            inventory(log(False),True,50)
        with self.assertRaises(ValueError):
            inventory(log(True).replace("1e-50","0.25"),True,50)
        with self.assertRaises(ValueError):
            inventory(log(True).replace("1e-50","0",1),True,50)
        self.assertEqual(inventory(log(False),False,50)["mask_mass_code"],.1)

    def test_paired_reports(self):
        with gzip.open(BASE/"run.log.gz","rt") as f:
            clock_log = "".join(line for line in f if "Fine step=" in line)
        self.assertEqual(len(clocks(clock_log)),9)
        with tempfile.TemporaryDirectory() as tmp:
            a,b = Path(tmp)/"control",Path(tmp)/"metal"
            for i,d in enumerate((a,b)):
                d.mkdir()
                for name in ("solver_revision.txt","baseline.nml","ic_source.txt","selected_inputs.sha256"):
                    (d/name).write_text("same")
                (d/"run.log").write_text(clock_log+log(i))
                (d/"reader_density_check.json").write_text(json.dumps(dict(levels=[dict(leaves=10)]*5)))
                calls = [dict(level=l,step=0,aexp=.01,time_code=t,leaf_updates=10,energy_unit_erg=2.+t,
                              nonfinite_cells=0,heating_rhs_code=1.,cooling_rhs_code=3.+i,
                              committed_energy_code=-2.-.5*i) for t,l in enumerate([12,12,11,10,9,8])]
                data = dict(thermal=dict(initial_T_over_mu_K=100.,coarse_table_updates=1,budget=dict(calls=calls)))
                (d/"density_floor_summary.json").write_text(json.dumps(data))
            self.assertIsNone(report(a)["inventory"]["metal_fraction"])
            result = report(b,a)
            self.assertEqual(result["inventory"]["metal_fraction"],1e-50)
            self.assertEqual(result["thermal"]["levels"][12]["net_source_delta_erg"],-5.)
            self.assertEqual(result["thermal"]["all_levels"]["committed_energy_delta_erg"],-13.5)
            (b/"run.log").write_text(clock_log+log(True).replace(" 0.1 ", " 0.2 "))
            with self.assertRaisesRegex(ValueError,"mask_mass_code"):
                report(b,a)
            (b/"run.log").write_text(clock_log+log(True))
            for key in ("time_code","aexp","leaf_updates","energy_unit_erg","nonfinite_cells"):
                bad = copy.deepcopy(data)
                bad["thermal"]["budget"]["calls"][1][key] += 1
                (b/"density_floor_summary.json").write_text(json.dumps(bad))
                with self.assertRaisesRegex(ValueError,"cooling call"):
                    report(b,a)
            (b/"selected_inputs.sha256").write_text("other")
            with self.assertRaisesRegex(ValueError,"Mismatched inputs"):
                report(b,a)
