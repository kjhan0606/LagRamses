"""Synthetic, irregularly spaced rings. No observational velocities."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "provenance/tools"))
from rar_zoom_equal_gbar import paired_features


def fixture():
    r = [1., 1.4, 2., 3., 4., 6.]
    def curve(log_bump):
        return dict(median_m_s2=(1.e-10*np.asarray(r)**-.8*10.**np.asarray(log_bump)).tolist())
    native = dict(curve(0.), max_width_kpc=[.1]*6, center_hits=[0]*6,
                  support=[dict(radii_kpc=r[i:i+3], disjoint_rings=True) for i in range(4)])
    cases = {}
    for key in ("base", "wide", "fine"):
        fields = dict(baryon=dict(median_m_s2=[1e-11,2e-11,3e-11,4e-11,2e-11,1e-11]),
                      halo=curve(0.), qumond=curve([0., -.02, 0., 0., .03, 0.]))
        source = dict(snapshot="synthetic", center_box=[.5]*3, physical_box_kpc=64.,
                      scale_factor=1., time_seconds=1., dark_component="cdm",
                      mesh=16 if key=="base" else 32, level=7 if key=="fine" else 6)
        cases[key] = dict(radii_kpc=r, fields=fields, source=source,
                          disc_normal=[0,0,1], major=[1,0,0], azimuths_rad=[0.,1.])
    return dict(native=native, cases=cases)


class EqualGbar(unittest.TestCase):
    def test_signed_bends(self):
        out = paired_features(fixture(), 0.)
        json.dumps(out, allow_nan=False)
        self.assertEqual(out["counts"]["candidates"], 1)
        row, = out["pairs"]
        self.assertTrue(row["native_support_certified"])
        self.assertTrue(row["same_nonzero_gap_sign"])
        for result in row["contrasts"].values():
            self.assertAlmostEqual(result["inner_dex"]["qumond"], -.02)
            self.assertAlmostEqual(result["outer_dex"]["qumond"], .03)
            self.assertAlmostEqual(result["qumond_minus_control_dex"]["halo"], .05)

    def test_selection_and_masks(self):
        data = fixture()
        fields = data["cases"]["fine"]["fields"]
        fields["baryon"]["median_m_s2"][4] *= 10**.02
        self.assertEqual(paired_features(data, .019)["counts"]["outside_tolerance"], 1)
        fields["halo"]["median_m_s2"][4] *= 10**.1
        self.assertFalse(paired_features(data, .02)["pairs"][0]["same_nonzero_gap_sign"])
        fields["qumond"]["median_m_s2"][0] = 0.
        out = paired_features(data, .02)
        self.assertEqual(out["counts"]["matched"], 1)
        self.assertEqual(out["pairs"][0]["unsupported"], ["fine/qumond"])
        self.assertNotIn("contrasts", out["pairs"][0])
        fields["baryon"]["median_m_s2"][4] = -1.
        self.assertEqual(paired_features(data, .02)["counts"]["nonpositive_center"], 1)

    def test_sampling_and_inputs(self):
        data = fixture()
        data["native"]["max_width_kpc"] = [1.]*6
        self.assertFalse(paired_features(data, 0.)["pairs"][0]["native_support_certified"])
        data["native"]["max_width_kpc"] = [.1]*6
        data["native"]["center_hits"][3] = 1
        self.assertFalse(paired_features(data, 0.)["pairs"][0]["native_support_certified"])
        data["cases"]["wide"]["source"]["snapshot"] = "different"
        with self.assertRaisesRegex(ValueError, "snapshot"):
            paired_features(data, .01)
        with self.assertRaisesRegex(ValueError, "tolerance"):
            paired_features(fixture(), np.nan)
