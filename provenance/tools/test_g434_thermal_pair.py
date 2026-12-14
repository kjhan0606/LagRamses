import copy
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

from lcdm_g434_thermal_pair import paired, settings

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT/"results/lcdm_g434_enclosing_z99_1746560/reader_1746923"


class ThermalTest(unittest.TestCase):
    def test_actual_settings(self):
        script = (ROOT/"tools/lcdm_g434_l12_density_reader.sbatch").read_text()
        transform = script.split("    cooling=.true.\n    haardt_madau=.true.\n")[1].split("    for setting")[0]
        ref = (BASE/"effective.nml").read_text()
        with tempfile.TemporaryDirectory() as root:
            path = Path(root)/"effective.nml"
            path.write_text(ref)
            subprocess.run(["bash","-ec",'root=$1\n'+transform,"test",root],check=True)
            current = path.read_text()
        settings(ref,current)
        enriched = current.replace("  metal=.false.", "  metal=.true.")
        settings(ref,enriched,metal=True)
        with self.assertRaises(ValueError):
            settings(ref,enriched)
        with self.assertRaises(ValueError):
            settings(ref,current,metal=True)
        with self.assertRaises(ValueError):
            settings(ref,current.replace("aout=1.1","aout=0.1"))

    def test_calls(self):
        ref = json.loads((BASE/"reader_density_check.json").read_text())
        calls = [dict(level=i,leaf_updates=50,heating_rhs_code=4.,cooling_rhs_code=5.,
                      committed_energy_code=-.75,energy_unit_erg=2.) for i in range(8,13)]
        calls.append(dict(calls[-1],energy_unit_erg=4.))
        summary = dict(status="detailed",thermal=dict(initial_T_over_mu_K=90.,
                       budget=dict(calls=calls,nonfinite_updates=0)))
        result = paired(ref,ref,summary)["levels"][-1]
        self.assertEqual(result["net_source_erg"],-6.)
        self.assertEqual(result["stored_minus_source_erg"],1.5)
        changed = copy.deepcopy(ref)
        changed["levels"][0]["leaves"] += 1
        with self.assertRaises(ValueError):
            paired(ref,changed,summary)
        calls.pop(0)
        with self.assertRaises(ValueError):
            paired(ref,ref,summary)
