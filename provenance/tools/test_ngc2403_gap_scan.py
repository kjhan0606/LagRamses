import csv
from itertools import product
from pathlib import Path
import tempfile
import unittest

import numpy as np
from ngc2403_gap_scan import intervals, scan, run, dm_v2


class Scan(unittest.TestCase):
    def test_matched_sign_can_fail_across_numerical_choices(self):
        q = np.array([.1,.2])
        n = np.array([[.09,.08],[.19,.18]])
        row = intervals(q,n)
        self.assertAlmostEqual(row["matched_min_dex"],.01)
        self.assertAlmostEqual(row["crossed_min_dex"],-.09)
        self.assertEqual(row["signed_margin_dex"],0.)
        self.assertAlmostEqual(intervals(-q,n)["signed_margin_dex"],-.18)

    def test_an_individual_halo_can_remove_margin(self):
        r = np.array([1.,2.,4.])
        q = np.tile([1.,10**.05,1.],(7,1))
        b = np.ones_like(q)
        h = np.ones((9,3))
        row, = scan(r,q,b,h)
        self.assertAlmostEqual(row["union_signed_margin_dex"],.1)
        h[8,1] = 2.
        row, = scan(r,q,b,h)
        self.assertEqual(row["union_signed_margin_dex"],0.)
        b[0,0] = -1.
        with self.assertRaises(ValueError):
            list(scan(r,q,b,h))

    def test_two_sequences_and_both_stellar_masses(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root/"inputs"
            inp.mkdir()
            grid = ["stellar_ml,radius_kpc,qumond_256,qumond_512,qumond_1024,photometric_nfw_256,photometric_nfw_512,photometric_nfw_1024"]
            boxes = ["stellar_ml,radius_kpc,model,box_kpc,vmodel_km_s,gbar_m_s2"]
            halo = ["distance_mpc,stellar_offset_dex,c_offset_dex,dmo_m200c_msun,r200c_kpc,concentration"]
            ref = ["stellar_ml,radius_kpc,vbar,vnfw,gbar_m_s2"]
            for x,y in product((.15,0,-.15),(.11,0,-.11)):
                halo.append(f"3.16,{x},{y},1e10,50,{10+y}")
            for ml,r in product((.5,.7),range(1,65)):
                v = np.sqrt(400+dm_v2(r,1.e10,50,10))
                ref.append(f"{ml},{r},20,{v},1")
                grid.append(f"{ml},{r},30,30,30,{v},{v},{v}")
                for side in (64,96,128,192,256):
                    boxes.append(f"{ml},{r},vqumond,{side},30,1")
            for path,lines in ((root/"resolution_rings.csv",grid),(inp/"boxes.csv",boxes),
                               (inp/"halo.csv",halo),(inp/"photometric.csv",ref)):
                path.write_text("\n".join(lines)+"\n")
            run(root)
            with (root/"native_gaps.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows),2*(62+60+56))
            self.assertEqual({x["stellar_ml"] for x in rows},{"0.5","0.7"})
            self.assertLess(max(abs(float(x["mesh_last_shift_dex"])) for x in rows),1.e-12)
            (inp/"halo.csv").write_text("\n".join(halo[:-1]))
            with self.assertRaisesRegex(ValueError,"halo grid"):
                run(root)
