import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from ngc2403_feature_grid import SAMPLE, feature, changes, report


class FeatureGrid(unittest.TestCase):
    def test_same_angles_and_signed_crossings(self):
        np.testing.assert_allclose(SAMPLE,[12.8375,14.8125,16.7875])
        def sample(bump):
            return np.array([1.,10**(bump/2),1.])
        a = feature(SAMPLE,sample(.3),sample(.25))
        b = feature(SAMPLE,sample(.1),sample(.05))
        row, = changes({512:a,1024:b})
        self.assertAlmostEqual(row["matched_gap_change_dex"],0.)
        self.assertFalse(row["sign_preserved"])
        np.testing.assert_allclose(row["crossed_gap_dex"],[[.05,.25],[-.15,.05]])
        with self.assertRaises(ValueError):
            feature(SAMPLE+.1,sample(.1),sample(.2))

    def test_two_sequences_with_same_intersection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs = root/"inputs"
            inputs.mkdir()
            tables = {"resolution_rings.csv":["stellar_ml,radius_kpc,qumond_256,qumond_512,qumond_1024,photometric_nfw_256,photometric_nfw_512,photometric_nfw_1024"],
                      "inputs/boxes.csv":["stellar_ml,radius_kpc,model,box_kpc,vmodel_km_s,gbar_m_s2"],
                      "inputs/photometric.csv":["stellar_ml,radius_kpc,vbar,vnfw,vqumond,gbar_m_s2"]}
            for ml in (.5,.7):
                for r in (12,15,17):
                    tables["resolution_rings.csv"].append(f"{ml},{r},9,10,11,4,5,6")
                    tables["inputs/photometric.csv"].append(f"{ml},{r},3,5,12,2")
                    for side in (64,96,128,192,256):
                        tables["inputs/boxes.csv"].append(f"{ml},{r},vqumond,{side},{10 if side==64 else 12},2")
            for path,rows in tables.items():
                (root/path).write_text("\n".join(rows)+"\n")
            anchor = {str(ml):dict(QUMOND=0.,NFW_nominal=0.) for ml in (.5,.7)}
            pilot = {"NGC2403":{"windows_by_halfwidth_kpc":{"2.0":{"fixed_models":anchor}}}}
            (inputs/"pilot.json").write_text(json.dumps(pilot))
            result = report(root)
            json.dumps(result,allow_nan=False)
            self.assertEqual(len(result["by_stellar_ml"]["0.7"]["box_changes"]),4)
            anchor["0.5"]["QUMOND"] = .1
            (inputs/"pilot.json").write_text(json.dumps(pilot))
            with self.assertRaises(AssertionError):
                report(root)
