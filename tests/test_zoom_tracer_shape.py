"""Paired shape distances with distinct velocity normalizations on shared ring sets."""
import json
import unittest
from copy import deepcopy

import numpy as np

from test_zoom_pair_power import many, noise, forecast
from test_zoom_pilot import plan


class TracerShape(unittest.TestCase):
    def test_two_scales(self):
        data = many()
        p = plan(data)
        p["tracers"][6:] = ["Halpha"]*7
        for case in data["cases"].values():
            halo = np.array(case["fields"]["halo"]["median_m_s2"])
            case["fields"]["qumond"]["median_m_s2"] = (halo*np.r_[[1.2]*6,[.8]*7]).tolist()
        out = forecast(data,noise(data),.03,pilot=p)
        self.assertGreater(out["free_scale"]["worst_linear_gap_lower"],1.)
        part = out["tracer_profile"]
        self.assertEqual(part["tracer_order"],["HI","Halpha"])
        self.assertEqual(part["shape"]["rank"],11)
        self.assertLess(np.max(part["shape"]["model_distances"]),1.e-10)
        self.assertEqual(part["same_pair_squared"]["bend_share"],[[None]*4]*3)
        json.dumps(out,allow_nan=False)

    def test_correlated_projection(self):
        data = many()
        p = plan(data)
        n = noise(data)
        for k,case in enumerate(data["cases"].values()):
            case["fields"]["qumond"]["median_m_s2"][3+k] *= 1.15
            case["coarse_cdm"] = dict(baryons_plus_finest_cdm=deepcopy(case["fields"]["halo"]))
        for mixed in (False,True):
            if mixed:
                p["tracers"][6:] = ["Halpha"]*7
            out = forecast(data,n,.03,pilot=p)
            part = out["tracer_profile"]
            cov = np.asarray(n["log10_acceleration_covariance_dex2"])
            inv = np.linalg.inv(cov)
            labels = np.asarray(p["tracers"])
            offsets = np.column_stack([labels==g for g in part["tracer_order"]]).astype(float)
            # Independent generalized least squares removal of tracer offsets.
            projection = inv-inv@offsets@np.linalg.inv(offsets.T@inv@offsets)@offsets.T@inv
            power = part["same_pair_squared"]
            for i,case in enumerate(data["cases"].values()):
                g = np.log10(np.array(case["fields"]["qumond"]["median_m_s2"])/data["native"]["median_m_s2"])
                self.assertAlmostEqual(power["shape"][i][-1],g@projection@g)
                self.assertAlmostEqual(power["bends"][i][-1],out["balanced_pairs"]["model_distances"][i][-1]**2)
                self.assertAlmostEqual(power["bend_share"][i][-1],1-power["outside_bends"][i][-1]/(g@projection@g))
            if not mixed:
                np.testing.assert_allclose(part["shape"]["model_distances"],out["free_scale"]["model_distances"])
            for name in ("shape","outside_bends"):
                self.assertEqual(part[name+"_coarse_cdm"]["status"],"measured")
                weights = part[name]["ring_weights_per_dex"]
                np.testing.assert_allclose(offsets.T@weights,0.,atol=1e-10)
            json.dumps(out,allow_nan=False)

    def test_discarded_ring_does_not_set_scale(self):
        data = many()
        p = plan(data)
        p["tracers"][6] = "unused"
        p["tracers"][7:] = ["Halpha"]*6
        n = noise(data)
        first = forecast(data,n,.03,pilot=p)
        self.assertEqual(first["tracer_profile"]["tracer_order"],["HI","Halpha"])
        self.assertEqual(first["tracer_profile"]["shape"]["rank"],10)
        self.assertNotIn(7.,first["used_radii_kpc"])
        data["native"]["median_m_s2"][6] = -1.
        n["log10_acceleration_covariance_dex2"][6][6] *= 100
        again = forecast(data,n,.03,pilot=p)
        self.assertEqual(first["tracer_profile"],again["tracer_profile"])
