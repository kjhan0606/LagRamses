import json
from pathlib import Path
import tempfile
import unittest

from ngc1744_gas_response import compare, sha256, write_csv, METRICS


class GasResponseTest(unittest.TestCase):
    def test_pair(self):
        with tempfile.TemporaryDirectory() as folder:
            paths = [Path(folder)/name for name in ("fine.csv","coarse.csv")]
            for path,config,values in zip(paths,("r00_t00","r10_t00"),((2,3,None),(-1,4,5))):
                row = dict(morphology="resolved",control="nfw",middle_kpc=2,sigma_kms=0,
                           radial_kms=0,gravity_config=config,tracer_config="r00_t00")
                row.update({"smoothed_gap_"+k:v for k,v in zip(METRICS,values)})
                write_csv(path,[row])
                pair = dict(gravity_config=config,tracer_config="r00_t00",target_config="r10_t00",
                            map_sha256={"r00_t00.npz":"fine"},gas_mass_msun=100,
                            fixed={"ml":.5},field={"mesh":256},beam_sha256="common")
                meta = dict(gas_pair=pair,transfer_sha256=sha256(path))
                path.with_suffix(".json").write_text(json.dumps(meta))
            result, = compare(*paths)
            self.assertEqual(result["delta_smoothed_gap_accel_m_s2"],-3.)
            self.assertFalse(result["same_nonzero_sign_accel_m_s2"])
            self.assertTrue(result["same_nonzero_sign_centered_accel_m_s2"])
            self.assertIsNone(result["delta_smoothed_gap_los_kms"])
            for key in ("fixed","field","beam_sha256","map_sha256"):
                original = pair[key]
                pair[key] = {"r00_t00.npz":"different"}
                paths[1].with_suffix(".json").write_text(json.dumps(meta))
                with self.assertRaisesRegex(ValueError,"Unmatched"):
                    list(compare(*paths))
                pair[key] = original
            paths[0].write_text("changed")
            with self.assertRaisesRegex(ValueError,"Changed"):
                list(compare(*paths))
