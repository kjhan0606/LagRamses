import json
from pathlib import Path
import tempfile
import unittest
import numpy as np

from ngc1744_forces import RADII
from ngc1744_rar import GRIDS, MODELS, PHI, compare, features, sensitivity, sha256


def curves(bump):
    fields = {}
    for model in MODELS:
        pair = np.zeros((2,13,64))
        pair[0] = 1e-10/RADII[:,None]
        if model == "qumond":
            pair[0,6] *= 10**bump
        for suffix in ("","_relative"):
            for morph in ("resolved","circular"):
                fields[morph+"_"+model+suffix] = pair.copy()
    return fields


class CurvatureTest(unittest.TestCase):
    def test_power_law_and_bump(self):
        rows = list(features(RADII,curves(.05)))
        self.assertEqual(len(rows),108)
        for row in rows:
            self.assertAlmostEqual(row["newton_dex"],0.)
            if row["middle_kpc"] == RADII[6]:
                self.assertAlmostEqual(row["gap_nfw_dex"],.05)
                self.assertAlmostEqual(row["gap_local_dex"],.05)

    def test_sector(self):
        data = curves(0.)
        data["resolved_newton"][0,6,:] = -1.
        row = list(features(RADII,data))[4]
        self.assertIsNone(row["gap_empirical_dex"])
        self.assertAlmostEqual(row["gap_nfw_dex"],0.)

    def test_sensitivity(self):
        rows = [list(features(RADII,curves(v))) for v in (.05,.06,-.02)]
        result = list(sensitivity(rows))[12]
        self.assertAlmostEqual(result["mesh_shift_dex"],.01)
        self.assertAlmostEqual(result["box_shift_dex"],-.07)
        self.assertFalse(result["same_nonzero_sign"])
        rows[1][0]["sector"] = "other"
        with self.assertRaises(ValueError):
            list(sensitivity(rows))

    def test_reference_set(self):
        with tempfile.TemporaryDirectory() as tmp:
            roots = []
            for i,(mesh,box) in enumerate(GRIDS):
                root = Path(tmp)/str(i)
                roots.append(root)
                (root/"products").mkdir(parents=True)
                (root/"COMPLETE").write_text("NGC1744_REFERENCE_FORCES_COMPLETE")
                (root/"revision.txt").write_text("a"*40)
                report = dict(mesh=mesh,box_kpc=box,solver="discrete_reference",source_sha256="b"*64,
                              heights_kpc=[.3,.2],m200_msun=1e11,r200_kpc=100,c200=10)
                (root/"products/report.json").write_text(json.dumps(report))
                np.savez(root/"products/fields.npz",radius_kpc=RADII,phi_rad=PHI,**curves(.05))
                (root/"artifacts.sha256").write_text("".join(
                    f"{sha256(root/name)}  {name}\n" for name in
                    ("revision.txt","products/report.json","products/fields.npz")))
            self.assertEqual(len(compare(roots)),324)
            with self.assertRaises(ValueError):
                compare(roots[::-1])
            (roots[1]/"revision.txt").write_text("changed")
            with self.assertRaises(ValueError):
                compare(roots)
