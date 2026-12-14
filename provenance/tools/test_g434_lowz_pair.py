import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

from lcdm_g434_lowz import reader_fields
from lcdm_g434_lowz_pair import COMMON, compare
from lcdm_g434_metal_pair import inventory
from test_g434_clock_pair import thermal
from test_g434_metal_pair import log, LIVE


class LowZPair(unittest.TestCase):
    def test_modes(self):
        runner = Path(__file__).with_name("lcdm_g434_l12_density_reader.sbatch").read_text()
        parser = runner[runner.index("clock_mode="):runner.index("check_group434_mass()")]
        command = ('set -eu\nbase=/synthetic\n'+parser+
                   'echo "$clock_variant" "$1" "$4" "${element_args[@]}" "${zero_args[@]}"')
        for mode in ("zeroz","lowz"):
            out = subprocess.check_output(["bash","-c",command,"runner","--clock-integrated-"+mode,
                                         "a"*40,"1746560","100","b"*64,"99"],text=True)
            self.assertEqual(out.split(),[mode,"--enclosing-z99-metal","99","--lowz"]+
                             (["--zero"] if mode=="zeroz" else []))

    def test_zero_mass(self):
        raw = log(True).replace("1e-50 0.0 0.0 ","0.0 0.75 0.25 ")
        result = inventory(raw,True,50,lowz=True,zero=True)
        self.assertTrue(result["lowz_check"]["zero_control"])
        for bad in (raw.replace("0.0 0.75","1e-50 0.75"),raw.replace("0.75 0.25","0.76 0.24")):
            with self.assertRaises(ValueError):
                inventory(bad,True,50,lowz=True,zero=True)
        with self.assertRaises(ValueError):
            inventory(raw,True,50,lowz=True)

    def test_pair(self):
        def checksum(d, names, dest):
            lines = [hashlib.sha256((d/name).read_bytes()).hexdigest()+"  "+name for name in names]
            (d/dest).write_text("\n".join(lines)+"\n")
        with tempfile.TemporaryDirectory() as tmp:
            roots = [Path(tmp)/name for name in ("zero","low")]
            for i,d in enumerate(roots):
                d.mkdir()
                zero = not i
                inputs = COMMON+("control.sha256","clock_mode.txt","lcdm_g434_lowz.py","scalar_layout.json","lowz.sha256")
                for name in inputs:
                    (d/name).write_text(name)
                (d/"clock_mode.txt").write_text("integrated")
                (d/"baseline.nml").write_text("  metal=.false.\n  cooling=.false.\n  haardt_madau=.false.\n")
                (d/"effective.nml").write_text("  metal=.true.\n  cooling=.true.\n  haardt_madau=.true.\n  cooling_method='original'\n"
                                               "  cooling_varmax=4.0d0\n  J21=0.0d0\n  z_reion=8.5d0\n")
                (d/"COMPLETE").write_text("RAMSES_dumps=0\n")
                fields = reader_fields(zero)
                (d/"scalar_layout.json").write_text(json.dumps(dict(zero_control=zero,passive_fractions=fields)))
                paths = []
                for level in range(8,13):
                    (d/f"ic{level}").mkdir()
                    for slot,value in fields.items():
                        paths.append(f"ic{level}/ic_pvar_{slot:05d}")
                        (d/paths[-1]).write_text(str(value))
                checksum(d,paths,"lowz.sha256")
                checksum(d,inputs,"inputs.sha256")
                clock = dict(mode="integrated",duration_ratios=[.75]*16,checked_calls=16,integrated_Myr=1.)
                state = dict(control_path="same",fine_steps=[],initial_dm_by_rank={},cooling_leaves_by_level=LIVE,
                             gas_mass_audit=dict(within_initial_interval=True),thermal={"huge":1e30},
                             inventory=dict(lowz_check=dict(zero_control=zero)))
                files = {"thermal_pair.json":dict(clock_audit=dict(native_clock=clock)),
                         "scalar_inventory.json":state,"density_floor_summary.json":dict(thermal=thermal(1.+i*.25)),
                         "reader_density_check.json":{}}
                for name,data in files.items():
                    (d/name).write_text(json.dumps(data))
                checksum(d,["inputs.sha256",*files],"artifacts.sha256")
            result = compare(*roots)
            self.assertEqual(result["low_vs_zero"]["all_levels"]["committed_energy_delta_erg"],-16.)
            with self.assertRaisesRegex(ValueError,"composition"):
                compare(*roots[::-1])
            (d/paths[-1]).write_text("corrupt")
            with self.assertRaisesRegex(ValueError,"Unverified"):
                compare(*roots)
