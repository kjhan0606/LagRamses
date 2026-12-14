"""Cross-check zoom candidate support against the observed galaxy selector."""
import json
import unittest

import numpy as np

from test_zoom_equal_gbar import fixture
from test_zoom_pair_power import many, noise
from ngc2403_cpu512_radial_holdout import M_PER_KPC
from ngc7793_bend_data import select
from rar_zoom_equal_gbar import paired_features, pilot_window
from rar_zoom_pair_power import forecast


def plan(data):
    r = data["cases"]["base"]["radii_kpc"]
    return dict(radii_kpc=r, tracers=["HI"]*len(r))


class Pilot(unittest.TestCase):
    def test_match_all_pairs_including_skipped_tracers(self):
        data = many()
        p = plan(data)
        r = np.asarray(p["radii_kpc"])
        for mixed in (False,True):
            if mixed:
                p["tracers"][3] = "Halpha"
            observed = select(r,1.e-11*r*M_PER_KPC/1.e6,p["tracers"])
            zoom = paired_features(data,.03,pilot=p)
            def key(row):
                return row["stride"],tuple(row["inner_kpc"]),tuple(row["outer_kpc"])
            self.assertEqual([key(x) for x in observed if x["tracer"]],
                             [key(x) for x in zoom["pairs"]])
            self.assertEqual(bool(zoom["counts"]["mixed_tracer"]),mixed)

    def test_physical_cuts(self):
        idx = np.arange(3)
        for r, v, ok in (([1,1.1,1.5],100,True),([1,2,5],100,True),
                         ([.99,2,3],101,False),([1,2,5.1],100,False),
                         ([1,1.1,1.4],100,False),([1,2,3],99,False)):
            self.assertEqual(pilot_window(np.array(r),np.full(3,v),idx),ok)
        data = fixture()
        data["cases"]["wide"]["fields"]["baryon"]["median_m_s2"][0] = 1.e-13
        self.assertEqual(forecast(data,noise(data),.05)["status"],"forecast")
        out = forecast(data,noise(data),.05,pilot=plan(data))
        self.assertEqual(out["status"],"no_supported_pairs")
        self.assertEqual(out["counts"]["outside_pilot_windows"],1)

    def test_constant_offset(self):
        data = many()
        for case in data["cases"].values():
            case["fields"]["qumond"]["median_m_s2"] = (1.2*np.array(data["native"]["median_m_s2"])).tolist()
        out = forecast(data,noise(data),.03,pilot=plan(data))
        json.dumps(out,allow_nan=False)
        self.assertGreater(out["full"]["worst_linear_gap_lower"],0.)
        for field in ("free_scale","balanced_pairs"):
            self.assertLess(np.max(out[field]["model_distances"]),1.e-10)

    def test_bad_plan(self):
        data = fixture()
        for p in [dict(plan(data),radii_kpc=[1]),dict(plan(data),tracers=[""]*6)]:
            with self.assertRaises(ValueError):
                paired_features(data,.03,pilot=p)
