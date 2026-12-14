import json
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import eye

from ddo52_profile_forecast import common_channels, forecast, SYSTEMIC_KMS


class Forecast(unittest.TestCase):
    def test_pilot_metadata(self):
        path = Path(__file__).resolve().parents[1]/"results/ddo52_hi_refit_1746289/products/cube_input.json"
        meta = json.loads(path.read_text())
        v = np.array(meta["channel_velocity_km_s"])
        stats = meta["off_line_noise"]
        off = stats["channels_zero_based"]
        use = common_channels(v,off,len(stats["spectral_noise_correlations"]))
        np.testing.assert_array_equal(use,np.arange(21,85))
        self.assertEqual(np.min(abs(np.subtract.outer(use,off))),4)
        for bad in (off[:3], off[::-1], [0,len(v)], [50,53]):
            with self.assertRaises(ValueError):
                common_channels(v,bad,3)

    def test_only_noise_planes(self):
        class OffLine:
            shape = (21,128,128)
            seen = []
            def __getitem__(self,index):
                if index not in (1,2,18,19):
                    raise AssertionError("Accessed emission or guard channel")
                self.seen.append(index)
                return np.random.default_rng(index).normal(size=self.shape[1:])
        cube = OffLine()
        stats = dict(channels_zero_based=[1,2,18,19],median_channel_rms_jy_beam=.01,
                     spectral_noise_correlations={"1":dict(median=.1)})
        meta = dict(off_line_noise=stats,centre_zero_based=[64.,64.])
        velocity = SYSTEMIC_KMS+np.arange(10,-11,-1)
        base = dict(qumond=np.full(24,SYSTEMIC_KMS), nfw_plus_baryons=np.full(24,SYSTEMIC_KMS+2.))
        with patch("ddo52_profile_forecast.profile_inputs",
                   return_value=(eye(24,format="csr"),np.ones(24),np.zeros((24,12)),base)):
            result = forecast(meta,np.eye(2)*2,velocity,np.ones(21),cube)
        self.assertEqual(cube.seen,stats["channels_zero_based"])
        self.assertEqual(result["data_dimension"],24*13)
        self.assertGreater(result["zero_flow_norm"],0.)
        for row in result["bounds"]:
            self.assertAlmostEqual(row["lower_norm"],result["zero_flow_norm"])
        json.dumps(result,allow_nan=False)
