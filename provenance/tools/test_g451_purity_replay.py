"""Run the same path conversion and units lookup as the production replay."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import h5py
from ramses_snapshot_units import M_PER_KPC


class TestReplay(unittest.TestCase):
    def test_snapshot_list_and_recorded_units(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            filename = folder/"data_00004.h5"
            # The sidecar supplies the physical length. The fallback would give 64 kpc.
            length = 63. * 100 * M_PER_KPC
            with h5py.File(filename, "w") as f:
                f.create_group("header").attrs.update(dict(
                    aexp=.0625, boxlen_ini=1.024, h0=100., nstep_coarse=17,
                    omega_b=.05, omega_m=.30))
                p = f.create_group("particles")
                p.attrs["npart_total"] = 2
                p["ptypep"] = [0, 0]
                fine = (1-.05/.30)*8**-12
                p["mass"] = [fine, fine*8]
                p["x_1"] = [.5, .5+11/63]
                p["x_2"] = p["x_3"] = [.5, .5]
            (folder/"info_00004.txt").write_text(
                f"aexp = .0625\nH0 = 100\nomega_m = .3\nunit_d = 1e-28\n"
                f"unit_l = {length}\nunit_t = {length/(1e7*1.024/.0625)}\n")
            prior = [dict(radius_kpc=r, fine_cdm_count=1, coarse_cdm_count=0,
                          coarse_cdm_fraction=0.) for r in (.25, .5, 1., 2., 4., 8.)]
            data = dict(aexp=.0625, step=17, box_kpc=63., inventory=dict(cdm=2, fine_cdm=1),
                        peak_apertures=dict(l=prior, q=prior))
            ref = dict(z=15., models=dict(l=data), peak_centres_box=dict(l=[.5]*3, q=[.5]*3))
            (folder/"resolution.json").write_text(json.dumps(ref))
            (folder/"snapshots.txt").write_text(f"step621 {filename} q.h5\n")
            cmd = [sys.executable, "-sB", str(Path(__file__).resolve().with_name("g451_purity_replay.py"))]
            run = subprocess.run(cmd, cwd=folder, text=True, capture_output=True)
            self.assertEqual(run.returncode, 0, run.stderr)
            out = json.loads(run.stdout)
            self.assertEqual(out["reproduced_apertures"], 12)
            for peak in ("l", "q"):
                rows = out["profiles"][peak]
                self.assertEqual(rows[5]["coarse_cdm_count"], 0)
                self.assertAlmostEqual(rows[6]["coarse_cdm_fraction"], 8/9)
