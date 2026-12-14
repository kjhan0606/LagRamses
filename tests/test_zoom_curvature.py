import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "provenance/tools"))
from rar_zoom_force_convergence import measure_change, model_gap


def profile(snapshot, bump, width, factor=1., center=False):
    rows = []
    for z in (0., 1.):
        for radius in (7., 1., 2.):
            g = factor * 1e-10 * radius**(-1.3) * (10**(bump-z*.1) if radius == 2 else 1.)
            rows.append(dict(height_physical_kpc=z, radius_physical_kpc=radius,
                             inward_force_median_m_s2=g, force_equivalent_speed_km_s=None,
                             cell_width_physical_min_median_max_kpc=[width]*3,
                             distinct_leaf_cells=64, azimuths_in_center_leaf=int(center)))
    return dict(snapshot=snapshot, rings=rows, scale_factor=1., center_box=[.5]*3,
                disc_normal=[0,0,1], physical_box_kpc=100., time_unit_seconds=1., azimuths_per_ring=64)


class Curvature(unittest.TestCase):
    def test_power_law_and_changed_normalization(self):
        a = measure_change(profile("a",.1,1),profile("b",.1,.5,2.))
        first, second = a["curvature"]
        self.assertAlmostEqual(first["fine_dex"],.1)
        self.assertAlmostEqual(second["fine_dex"],0.)
        self.assertAlmostEqual(first["change_dex"],0.)
        self.assertAlmostEqual(first["absolute_weighted_shift_dex"],2*np.log10(2.))
        self.assertTrue(first["all_max_widths_decreased"])

    def test_shared_drift_can_hide_sign_reversal(self):
        a = measure_change(profile("a",.3,1),profile("b",.1,.5))
        b = measure_change(profile("c",.25,1),profile("d",.05,.5))
        gap = list(model_gap(a,b))[0]
        self.assertAlmostEqual(gap["primary_minus_control"]["fine_fine_dex"],.05)
        self.assertAlmostEqual(gap["primary_minus_control"]["coarse_coarse_dex"],.05)
        self.assertAlmostEqual(gap["minimum_dex"],-.15)
        self.assertFalse(gap["same_nonzero_sign"])
        c = measure_change(profile("e",0.,1),profile("f",0.,1,center=True))
        stable = list(model_gap(a,c))[0]
        self.assertTrue(stable["same_nonzero_sign"])
        self.assertFalse(stable["both_refined_without_center_overlap"])
        with self.assertRaises(ValueError):
            list(model_gap(a,dict(c,scale_factor=.9)))

    def test_fine_gap_error_budget(self):
        a = measure_change(profile("a",.00451,1),profile("b",.00451,.5))
        b = measure_change(profile("c",.00244,1),profile("d",.00244,.5))
        row = list(model_gap(a,b))[0]
        self.assertAlmostEqual(row["equal_log_force_error_limit_dex"],.00207/4)
        self.assertAlmostEqual(row["symmetric_fractional_force_error_limit"],.0011908781268)
        flat = measure_change(profile("e",0.,1),profile("f",0.,.5,2.))
        self.assertFalse(list(model_gap(flat,flat))[0]["same_nonzero_sign"])

    def test_no_log_of_outward_force(self):
        bad = profile("a",.2,1)
        bad["rings"][0]["inward_force_median_m_s2"] = -1.e-11
        a = measure_change(bad,profile("b",.1,.5))
        b = measure_change(profile("c",.2,1),profile("d",.1,.5))
        gaps = list(model_gap(a,b))
        self.assertEqual([g["status"] for g in gaps],["unsupported","measured"])
        json.dumps(gaps,allow_nan=False)
