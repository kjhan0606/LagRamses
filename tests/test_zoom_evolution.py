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

    def test_shared_reference_cancels(self):
        a,b,p = inputs()
        row, = compare(a,b,p)["pairs"]
        prior = row["rar_bends"]
        for key in b["cases"]:
            b["cases"][key]["fields"]["baryon"]["median_m_s2"][0] *= 2
        row, = compare(a,b,p)["pairs"]
        after = row["rar_bends"]
        for model in ("qumond","halo"):
            self.assertNotEqual(prior["relative_to_empirical"][model]["whole_dex"],
                                after["relative_to_empirical"][model]["whole_dex"])
        for control,report in after["qumond_minus_control"].items():
            for case,detail in row["cases"].items():
                for label in RUNS:
                    self.assertAlmostEqual(report["whole_dex"][label+"_"+case],
                                           detail["qumond_minus_control"][control][label+"_dex"])
            np.testing.assert_allclose(report["ring_range_dex"],
                                       prior["qumond_minus_control"][control]["ring_range_dex"],atol=1e-13)

    def test_compensating_ring_changes(self):
        from itertools import product
        from rar_zoom_evolution import bend_range
        w = np.array([.5,-1,.5,-.5,1,-.5])
        data = dict(a=np.array([0.,0.,0.,0.,.1,0.]),b=np.array([0.,-.3,0.,0.,-.2,0.]))
        report = bend_range(data,w)
        self.assertTrue(report["whole_sign_stable"])
        self.assertFalse(report["ring_sign_stable"])
        scores = [sum(w[i]*data[k][i] for i,k in enumerate(keys)) for keys in product(data,repeat=6)]
        np.testing.assert_allclose(report["ring_range_dex"],[min(scores),max(scores)])
        self.assertEqual(report["extra_log_error_to_zero_dex"],0.)
        self.assertAlmostEqual(bend_range(dict(a=data["a"]),w)["extra_log_error_to_zero_dex"],.025)

    def test_missing_coarse_control(self):
        a,b,p = inputs()
        b["cases"]["wide"]["coarse_cdm"]["baryons_plus_finest_cdm"] = dict(median_m_s2=[0.]*6)
        row, = compare(a,b,p)["pairs"]
        gaps = row["rar_bends"]["qumond_minus_control"]
        self.assertEqual(gaps["halo_without_coarse"],dict(unavailable=["finer_wide"]))
        self.assertIn("ring_range_dex",gaps["halo"])

    def test_local_census_and_nonlocal_response(self):
        a,b,p = inputs()
        edges = [.7,1.2,1.7,2.4,3.5,5.,7.]
        for j,report in enumerate((a,b)):
            rings = [dict(inner_kpc=lo,outer_kpc=hi,coarser_cdm_count=0,
                          coarser_fraction_of_cdm_mass=0. if i else None,
                          gas_marker=dict(above_cut_mass_fraction=.25+.25*j))
                     for i,(lo,hi) in enumerate(zip(edges,edges[1:]))]
            report["resolution_audit"]["census"]["disc_annuli"] = dict(
                normal=[0,0,1],half_height_kpc=.3,rings=rings,birth_mask=dict(cut=.5))
        case = b["cases"]["wide"]
        retained = case["fields"]["halo"]["median_m_s2"].copy()
        retained[4] *= 10**(-.02)
        case["coarse_cdm"]["baryons_plus_finest_cdm"] = dict(median_m_s2=retained)
        b["resolution_audit"]["rings"][4]["full_minus_retained_log_force_dex"]["wide"] = .02
        out = compare(a,b,p)
        json.dumps(out,allow_nan=False)
        rings = out["disc_comparison"]["rings"]
        self.assertIsNone(rings[0]["coarse_mass_fraction_change"])
        self.assertEqual(rings[4]["coarse_mass_fraction_change"],0.)
        self.assertEqual(rings[4]["above_cut_mass_fraction_change"],.25)
        pair, = out["pairs"]
        self.assertEqual(pair["disc_indices"],list(range(6)))
        diff = pair["coarse_removal_response"]["wide"]
        self.assertGreater(diff["change_dex"],0)
        self.assertAlmostEqual(diff["change_dex"],diff["ring_changes_dex"][4])
        self.assertAlmostEqual(diff["change_dex"],diff["absolute_sum_dex"])
        disc = b["resolution_audit"]["census"]["disc_annuli"]
        disc["birth_mask"]["cut"] = .6
        self.assertNotIn("above_cut_mass_fraction_change",compare(a,b,p)["disc_comparison"]["rings"][4])
        disc["half_height_kpc"] = .4
        with self.assertRaisesRegex(ValueError,"apertures"):
            compare(a,b,p)
        disc["half_height_kpc"] = .3
        b["resolution_audit"]["rings"][0]["full_minus_retained_log_force_dex"]["base"] = .01
        with self.assertRaisesRegex(ValueError,"ring force shift"):
            compare(a,b,p)
