"""Synthetic matched-source checks. No galaxy data are read."""
import json
import unittest

import numpy as np

from test_zoom_curvature import profile
from rar_zoom_matched_rar import compare, G_DAGGER


def cases():
    pairs = {m: [profile(m+str(i), 0., 1./(1+i)) for i in range(2)]
             for m in ("baryon", "qumond", "halo")}
    for i in range(2):
        for j, row in enumerate(pairs["baryon"][i]["rings"]):
            g = row["inward_force_median_m_s2"]
            ref = g / (1-np.exp(-np.sqrt(g / G_DAGGER)))
            for m in ("qumond", "halo"):
                bump = .03 if m == "qumond" and row["radius_physical_kpc"] == 2 else 0.
                pairs[m][i]["rings"][j]["inward_force_median_m_s2"] = ref*10**bump
    return pairs


class Matched(unittest.TestCase):
    def test_empirical_curve_and_local_feature(self):
        result = compare(**cases())
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["excluded_off_plane_locations"], 3)
        self.assertIsNone(result["contrasts"][0]["radial_support"]["halo"]["fine"])
        self.assertEqual([r["radius_kpc"] for r in result["rings"]], [1,2,7])
        for row in (result["rings"][1], result["contrasts"][0]):
            self.assertAlmostEqual(row["residuals"]["qumond"]["minimum_dex"], .03)
            self.assertFalse(row["residuals"]["halo"]["same_nonzero_sign"])
            self.assertAlmostEqual(row["residuals"]["qumond_minus_halo"]["maximum_dex"], .03)

    def test_coherent_normalization_can_hide_local_sensitivity(self):
        pairs = cases()
        for ring in pairs["qumond"][0]["rings"]:
            ring["inward_force_median_m_s2"] *= 10**.05
        row = compare(**pairs)["contrasts"][0]
        self.assertEqual(len(row["sampling_issues"]), 6)
        self.assertIn("halo_fine_unknown_support", row["sampling_issues"])
        gap = row["residuals"]["qumond_minus_halo"]
        self.assertTrue(gap["same_nonzero_sign"])
        self.assertFalse(gap["ringwise"]["same_nonzero_sign"])
        self.assertAlmostEqual(gap["ringwise"]["minimum_dex"], -.02)
        self.assertAlmostEqual(gap["ringwise"]["maximum_dex"], .08)

    def test_independent_endpoint_enumeration(self):
        from itertools import product
        from rar_zoom_matched_rar import ringwise_range
        rng = np.random.default_rng(234)
        x, y = rng.normal(size=(2, 3, 2))
        w = np.array([-.31, 1., -.69])
        result = ringwise_range(x, y, w)
        values = [sum(w[j]*(x[j, bits[j]]-y[j, bits[j+3]]) for j in range(3))
                  for bits in product(range(2), repeat=6)]
        self.assertAlmostEqual(result["minimum_dex"], min(values))
        self.assertAlmostEqual(result["maximum_dex"], max(values))

    def test_shared_baryon_uncertainty_cancels(self):
        pairs = cases()
        pairs["baryon"][0]["rings"][2]["inward_force_median_m_s2"] *= 2
        pairs["baryon"][1]["rings"][2]["azimuths_in_center_leaf"] = 1
        row = compare(**pairs)["contrasts"][0]
        self.assertTrue(row["touches_center_leaf"])
        self.assertFalse(row["residuals"]["qumond"]["same_nonzero_sign"])
        gap = row["residuals"]["qumond_minus_halo"]
        self.assertAlmostEqual(gap["minimum_dex"], .03)
        self.assertAlmostEqual(gap["maximum_dex"], .03)
        self.assertAlmostEqual(gap["ringwise"]["minimum_dex"], .03)
        self.assertIn("center_overlap", row["sampling_issues"])

    def test_unsupported_windows_retain_signed_forces(self):
        pairs = cases()
        pairs["baryon"][1]["rings"][2]["inward_force_median_m_s2"] = -1.e-11
        result = compare(**pairs)
        self.assertEqual(result["rings"][1]["inward_m_s2"]["baryon"][1], -1.e-11)
        self.assertEqual(result["contrasts"][0]["unsupported_models"], ["baryon"])
        self.assertNotIn("residuals", result["contrasts"][0])
        self.assertEqual(result["rings"][0]["status"], "measured")

    def test_geometry_and_identity(self):
        pairs = cases()
        for report in pairs["halo"]:
            report["disc_normal"] = [0.,1.,0.]
        with self.assertRaisesRegex(ValueError, "disc_normal"):
            compare(**pairs)
        pairs = cases()
        pairs["qumond"] = pairs["halo"]
        with self.assertRaisesRegex(ValueError, "distinct"):
            compare(**pairs)

    def test_hdf5_ring_to_residual(self):
        from pathlib import Path
        import tempfile
        from test_rar_zoom_force_convergence import write_snapshot
        from rar_zoom_ring_forces import measure
        with tempfile.TemporaryDirectory() as tmp:
            pairs = {}
            for model, strength in (("baryon",1.), ("qumond",3.), ("halo",2.)):
                pairs[model] = []
                for level in (4, 5):
                    path = Path(tmp) / f"{model}_{level}.h5"
                    write_snapshot(path, level, strength)
                    pairs[model].append(measure(path, [1.25,2.25,3.25], [0.], [.5]*3, [0,0,1], 32))
            result = compare(**pairs)
        for row in result["rings"]:
            gap = row["residuals"]["qumond_minus_halo"]["dex"]
            for key in ("coarse_coarse", "fine_fine"):
                self.assertAlmostEqual(gap[key], np.log10(1.5))
        contrast = result["contrasts"][0]
        for model in ("baryon", "qumond", "halo"):
            for scale in ("coarse", "fine"):
                self.assertTrue(contrast["radial_support"][model][scale]["disjoint_rings"])
        self.assertEqual(contrast["sampling_issues"], [])
        self.assertTrue(contrast["all_max_widths_decreased"])
        self.assertFalse(contrast["touches_center_leaf"])
        self.assertAlmostEqual(contrast["residuals"]["qumond_minus_halo"]["dex"]["fine_fine"], 0.)
