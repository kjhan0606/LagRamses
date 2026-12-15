import json
import unittest

import numpy as np

from test_zoom_equal_gbar import fixture
from test_zoom_pilot import plan
from rar_zoom_evolution import compare, RUNS


def inputs():
    reports = [fixture(),fixture()]
    p = dict(plan(reports[0]),tolerance_dex=.03,parent_halo="synthetic",phase_reference="1",
             physics_reference="2",frame_rule="fixed")
    for j,(report,label) in enumerate(zip(reports,RUNS)):
        base = report["cases"]["base"]["source"]
        p[label] = dict(snapshot=label,center_box=base["center_box"],r200c_kpc=9.)
        classes = dict(reader=label)
        count = 150_000*8**j
        census = dict(snapshot=label,center_box=base["center_box"],scale_factor=1.,physical_box_kpc=64.,
                      r200c_physical_kpc=9.,cdm_initial_classes=classes,finest_cdm_particle_mass_msun=8.**(1-j),
                      finest_cdm_target_inside_r200c=1_000_000,finest_cdm_target_met_inside_r200c=count>=1_000_000,
                      apertures=[dict(finest_cdm_count=count)])
        disks = dict.fromkeys(("baryon","qumond","halo","halo_without_coarse"),0.)
        rings = [dict(radius_physical_kpc=r,wide_minus_base_dex=disks,fine_minus_base_dex=disks,
                      full_minus_retained_log_force_dex=dict.fromkeys(report["cases"],0.)) for r in p["radii_kpc"]]
        report["resolution_audit"] = dict(census=census,rings=rings)
        report["native"]["max_width_kpc"] = [.1/2**j]*6
        for case in report["cases"].values():
            case["source"].update(snapshot=label,cdm_initial_classes=classes)
            case["coarse_cdm"] = dict(baryons_plus_finest_cdm=case["fields"]["halo"])
    return *reports,p


class Evolution(unittest.TestCase):
    def test_identity_and_local_difference(self):
        a,b,p = inputs()
        q = b["cases"]["fine"]["fields"]["qumond"]["median_m_s2"]
        q[4] *= 10**.02
        out = compare(a,b,p)
        json.dumps(out,allow_nan=False)
        self.assertEqual(out["supported_count"],1)
        row, = out["pairs"]
        self.assertTrue(row["all_widths_decreased"])
        self.assertEqual(row["cases"]["wide"]["qumond_minus_control"]["halo"]["change_dex"],0.)
        pi,po = [np.prod(np.diff(np.log10(r))) for r in (p["radii_kpc"][:3],p["radii_kpc"][3:])]
        expected = .02*2*pi/(pi+po)
        for control in ("native","halo","halo_without_coarse"):
            self.assertAlmostEqual(row["cases"]["fine"]["qumond_minus_control"][control]["change_dex"],expected)

    def test_lost_and_unsupported_pairs(self):
        a,b,p = inputs()
        b["cases"]["wide"]["fields"]["baryon"]["median_m_s2"][4] *= 2.
        out = compare(a,b,p)
        self.assertEqual((out["union_count"],out["common_count"],out["supported_count"]),(1,0,0))
        self.assertEqual(out["pairs"][0]["state"]["finer"],"outside_selection")
        self.assertNotIn("cases",out["pairs"][0])
        p["tracers"][1] = "other"
        self.assertEqual(compare(a,b,p)["union_count"],0)
        a,b,p = inputs()
        b["native"]["center_hits"][0] = 1
        self.assertEqual(compare(a,b,p)["pairs"][0]["state"]["finer"],"native_unresolved")
        b["native"]["median_m_s2"][2] = 0.
        self.assertEqual(compare(a,b,p)["pairs"][0]["state"]["finer"],"nonpositive_force")

    def test_mismatches(self):
        a,b,p = inputs()
        p["finer"]["snapshot"] = "wrong"
        with self.assertRaisesRegex(ValueError,"Catalogue"):
            compare(a,b,p)
        a,b,p = inputs()
        b["resolution_audit"]["census"]["finest_cdm_particle_mass_msun"] = 8.
        with self.assertRaisesRegex(ValueError,"decreasing"):
            compare(a,b,p)
        a,b,p = inputs()
        b["cases"]["base"]["source"]["mesh"] *= 2
        with self.assertRaisesRegex(ValueError,"reconstruction"):
            compare(a,b,p)

    def test_separate_mass_and_spacing_limits(self):
        a,b,p = inputs()
        def evaluate():
            result = compare(a,b,p)
            row, = result["pairs"]
            self.assertEqual(result["matched_sampling_count"],int(row["matched_sampling"]))
            return row
        row = evaluate()
        self.assertFalse(row["matched_sampling"])
        self.assertTrue(row["sampling"]["finer"]["meets_count_and_width"])
        self.assertEqual(row["sampling"]["coarser"]["radii_at_or_above_100pc_kpc"],p["radii_kpc"])
        a["native"]["max_width_kpc"] = [.09]*6
        self.assertFalse(evaluate()["matched_sampling"])
        census = a["resolution_audit"]["census"]
        census["apertures"][0]["finest_cdm_count"] = 1_000_000
        census["finest_cdm_target_met_inside_r200c"] = True
        self.assertTrue(evaluate()["matched_sampling"])
        b["native"]["max_width_kpc"][2] = .09
        self.assertFalse(evaluate()["matched_sampling"])
        b["native"]["max_width_kpc"][2] = .05
        b["native"]["center_hits"][1] = 1
        self.assertFalse(evaluate()["matched_sampling"])
