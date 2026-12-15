"""Analytic checks for redundant matched bends and smooth-trend leakage."""
import json
import unittest

import numpy as np

from test_zoom_equal_gbar import fixture
from rar_zoom_equal_gbar import paired_features
from rar_zoom_pair_power import design, forecast, separation
from ngc2403_joint_shape import shape_coordinates
from ngc2403_radial_contrast import STRIDES, contrast_weights


def noise(data):
    r = np.asarray(data["cases"]["base"]["radii_kpc"])
    cov = .0001*(np.eye(len(r))+np.exp(-np.abs(r[:,None]-r)))
    return dict(radii_kpc=r.tolist(), log10_acceleration_covariance_dex2=cov.tolist())


def many():
    data = fixture()
    r = np.arange(1., 14.)
    x = np.log10(r)
    support = [dict(radii_kpc=r[idx].tolist(), disjoint_rings=True)
               for stride in STRIDES for idx in contrast_weights(x,stride)[0]]
    data["native"].update(median_m_s2=(1.e-10/r).tolist(), max_width_kpc=[.1]*len(r),
                          center_hits=[0]*len(r), support=support)
    for case in data["cases"].values():
        case["radii_kpc"] = r.tolist()
        fields = case["fields"]
        fields["baryon"]["median_m_s2"] = [1.e-11]*len(r)
        fields["halo"]["median_m_s2"] = (1.e-10/r).tolist()
        fields["qumond"]["median_m_s2"] = (1.e-10/r*10**(.05*x**2)).tolist()
    return data


class PairPower(unittest.TestCase):
    def test_scalar_and_opposed_controls(self):
        data = fixture()
        n = noise(data)
        out = forecast(data, n, 0.)
        json.dumps(out, allow_nan=False)
        w = design(n["radii_kpc"], paired_features(data, 0.)["pairs"])[0]
        expected = .05/np.sqrt(w @ n["log10_acceleration_covariance_dex2"] @ w)
        self.assertAlmostEqual(out["paired"]["worst_linear_gap_lower"], expected)
        self.assertFalse(out["spans_full_shape_on_used_rings"])
        self.assertEqual(out["free_quadratic"]["rank"], 0)
        data["native"]["median_m_s2"][4] *= 10**.1
        out = forecast(data, n, 0.)["paired"]
        self.assertGreater(np.min(out["model_distances"]), 0.)
        self.assertAlmostEqual(out["worst_linear_gap_upper"], 0., places=6)

    def test_singular_pair_covariance_and_quadratic(self):
        data = many()
        n = noise(data)
        out = forecast(data, n, 0.)
        result = out["paired"]
        self.assertGreater(len(out["retained_pair_indices"]), result["rank"])
        self.assertTrue(out["spans_full_shape_on_used_rings"])
        self.assertEqual(result["rank"], 11)
        self.assertGreater(result["worst_linear_gap_lower"], 0.)
        self.assertEqual(out["free_quadratic"]["rank"], result["rank"]-1)
        self.assertLess(out["free_quadratic"]["worst_linear_gap_upper"], 1.e-10)
        # Direct generalized inverse in pair space, including a repeated pair.
        rows = paired_features(data, 0.)["pairs"]
        w = design(n["radii_kpc"], rows+rows[:1])
        cov = np.asarray(n["log10_acceleration_covariance_dex2"])
        q = .05*np.log10(n["radii_kpc"])**2
        d = w @ q
        self.assertAlmostEqual(np.sqrt(d @ np.linalg.pinv(w@cov@w.T) @ d),
                               result["worst_linear_gap_lower"], places=8)
        t = shape_coordinates(w, np.linalg.cholesky(cov))
        q[4] += .03
        direct = separation(t, q[None], np.zeros((1,len(q))), cov)
        for case in data["cases"].values():
            case["fields"]["qumond"]["median_m_s2"][4] *= 10**.03
        updated = forecast(data, n, 0.)
        self.assertAlmostEqual(direct["worst_linear_gap_lower"],
                               updated["paired"]["worst_linear_gap_lower"], places=9)
        self.assertGreater(updated["free_quadratic"]["worst_linear_gap_lower"], .1)

    def test_local_quadratic_cancellation(self):
        data = fixture()
        n = noise(data)
        rows = paired_features(data,0.)["pairs"]
        x = np.log10(n["radii_kpc"])
        w = design(n["radii_kpc"], rows, balance=True)[0]
        np.testing.assert_allclose(w @ np.vander(x,3), 0., atol=1.e-14)
        self.assertAlmostEqual(np.sum(abs(w)),4.)
        result = forecast(data,n,0.)["balanced_pairs"]
        self.assertEqual(result["rank"],1)
        expected = w[4]*.03-w[1]*.02
        self.assertAlmostEqual(result["paired_gaps_dex"]["base"]["halo"][0],expected)
        self.assertAlmostEqual(result["worst_linear_gap_lower"],expected/result["sigma_dex"][0])
        for case in data["cases"].values():
            case["fields"]["qumond"]["median_m_s2"] = (1.e-10*10**(.3*x**2-.8*x)).tolist()
        out = forecast(data,n,0.)
        raw = design(n["radii_kpc"],rows)[0]
        p_in, p_out = np.prod(np.diff(x[:3])), np.prod(np.diff(x[3:]))
        sigma = np.sqrt(raw @ n["log10_acceleration_covariance_dex2"] @ raw)
        self.assertAlmostEqual(out["paired"]["worst_linear_gap_lower"],.3*abs(p_out-p_in)/sigma)
        self.assertLess(out["balanced_pairs"]["worst_linear_gap_upper"],1.e-10)
        equal = [dict(inner_kpc=[1.,2.,4.],outer_kpc=[8.,16.,32.])]
        r = 2.**np.arange(6)
        np.testing.assert_allclose(design(r,equal,balance=True),design(r,equal),atol=1.e-14)

    def test_bad_covariance_or_support(self):
        data = fixture()
        n = noise(data)
        data["native"]["center_hits"][0] = 1
        self.assertEqual(forecast(data,n,0.)["status"], "no_supported_pairs")
        n["log10_acceleration_covariance_dex2"] = np.ones((6,6))
        with self.assertRaisesRegex(ValueError, "Singular"):
            forecast(data,n,0.)
        n["radii_kpc"].reverse()
        with self.assertRaisesRegex(ValueError, "radii"):
            forecast(data,n,0.)

    def test_balanced_coarse_sensitivity(self):
        from copy import deepcopy
        data = fixture()
        n = noise(data)
        original = forecast(data,n,0.)
        self.assertEqual(original["balanced_coarse_cdm"]["status"],"unavailable")
        for case in data["cases"].values():
            case["coarse_cdm"] = dict(baryons_plus_finest_cdm=deepcopy(case["fields"]["halo"]))
        same = forecast(data,n,0.)["balanced_coarse_cdm"]
        margin = original["balanced_pairs"]["worst_linear_gap_lower"]
        self.assertGreater(margin,0.)
        self.assertAlmostEqual(same["frozen_joint_minimum"],margin)
        self.assertAlmostEqual(same["expanded"]["worst_linear_gap_lower"],margin)
        force = data["cases"]["fine"]["coarse_cdm"]["baryons_plus_finest_cdm"]["median_m_s2"]
        force[4] *= 10**.15
        out = forecast(data,n,0.)
        self.assertEqual(out["balanced_pairs"],original["balanced_pairs"])
        audit = out["balanced_coarse_cdm"]
        self.assertLess(audit["frozen_joint_minimum"],0.)
        self.assertAlmostEqual(audit["expanded"]["worst_linear_gap_upper"],0.,places=6)
        self.assertEqual(np.shape(audit["expanded"]["signed_linear_gaps"]),(3,7))
        force[4] = 0.
        invalid = forecast(data,n,0.)
        self.assertEqual(invalid["retained_pair_indices"],original["retained_pair_indices"])
        self.assertEqual(invalid["balanced_coarse_cdm"]["invalid_ring_indices"],{"fine":[4]})
        del data["cases"]["base"]["coarse_cdm"]
        with self.assertRaisesRegex(ValueError,"Incomplete"):
            forecast(data,n,0.)

    def test_distinct_reoptimized_direction(self):
        from copy import deepcopy
        data = many()
        for case in data["cases"].values():
            fields = case["fields"]
            fields["qumond"]["median_m_s2"][4] *= 10**.03
            kept = deepcopy(fields["halo"])
            kept["median_m_s2"][4] *= 10**.09
            kept["median_m_s2"][9] *= 10**.12
            case["coarse_cdm"] = dict(baryons_plus_finest_cdm=kept)
        out = forecast(data,noise(data),0.)
        stress = out["balanced_coarse_cdm"]
        self.assertLess(stress["frozen_joint_minimum"],0.)
        self.assertGreater(stress["expanded"]["worst_linear_gap_lower"],.1)
        self.assertLess(stress["expanded"]["worst_linear_gap_upper"],
                        out["balanced_pairs"]["worst_linear_gap_lower"])
        json.dumps(out,allow_nan=False)


class PartialRemoval(unittest.TestCase):
    def test_rank_switch(self):
        from rar_zoom_pair_power import partial_removal
        data = fixture()
        for case in data["cases"].values():
            case["azimuths_rad"] = [0.,1.,2.,3.]
            def field(row):
                return dict(inward_m_s2=[row],median_m_s2=[float(np.median(row))])
            case["fields"]["halo"] = field([1.,1.,1.,5.])
            case["coarse_cdm"] = dict(baryons_plus_finest_cdm=field([1.,1.,5.,1.]))
        def result():
            return partial_removal(data["cases"],np.array([True]),np.array([[.1],[.2]]),
                                   np.array([1.]))["base"]
        out = result()
        np.testing.assert_allclose(out["endpoint_minimum"],[.1,.2])
        self.assertEqual(out["sampled_minimum_removed_fraction"],.5)
        row = out["ring_order"][0]
        self.assertEqual(row["sampled_extrema_removed_fraction"],[.5,0.])
        for label in row["qumond_comparisons"]:
            self.assertEqual(label["status"],"reversal_sampled")
            self.assertLess(label["sampled_extrema_dex"][0],0.)
            self.assertGreater(label["sampled_extrema_dex"][1],0.)
        exact = np.array([.1,.2])-np.log10(2.)
        np.testing.assert_allclose(out["minimum_upper"],exact)
        self.assertTrue(np.all(np.array(out["minimum_lower"])<=exact+1.e-14))
        self.assertLess(max(out["minimum_upper"]),0.)
        data["cases"]["base"]["fields"]["halo"]["median_m_s2"] = [2.]
        with self.assertRaises(AssertionError):
            result()

    def test_frozen_forecast(self):
        from copy import deepcopy
        data = fixture()
        for case in data["cases"].values():
            h = case["fields"]["halo"]
            h["inward_m_s2"] = [[v,v] for v in h["median_m_s2"]]
            case["coarse_cdm"] = dict(baryons_plus_finest_cdm=deepcopy(h))
        result = forecast(data,noise(data),0.)["balanced_coarse_cdm"]
        for i,key in enumerate(result["retained_order"]):
            row = result["frozen_partial_removal"][key]
            expected = np.array(result["frozen_retained_gaps"])[:,i]
            for name in ("minimum_lower","minimum_upper","endpoint_minimum"):
                np.testing.assert_allclose(row[name],expected,atol=1.e-12)
        json.dumps(result,allow_nan=False)

    def test_ring_order_without_score_and_with_failed_neighbour(self):
        from rar_zoom_pair_power import partial_removal
        data = fixture()
        for case in data["cases"].values():
            def field(rows):
                return dict(inward_m_s2=rows,median_m_s2=np.median(rows,axis=1).tolist())
            case["fields"]["halo"] = field([[1,1],[4,4],[1,1]])
            case["coarse_cdm"] = dict(baryons_plus_finest_cdm=field([[-1,-1],[4,4],[2,2]]))
        out = partial_removal(data["cases"], np.array([True,False,True]),
                              np.log10([[1,3],[1,.5],[1,2]]),np.zeros(2))["base"]
        self.assertEqual(out["status"],"nonpositive_sample")
        bad, good = out["ring_order"]
        self.assertEqual(bad["status"],"nonpositive_sample")
        self.assertEqual(good["ring_index"],2)
        self.assertEqual([r["status"] for r in good["qumond_comparisons"]],
                         ["qumond_above","qumond_below","unresolved"])
        json.dumps(out,allow_nan=False)

    def test_bounds_alone_do_not_prove_reversal(self):
        from rar_zoom_pair_power import partial_removal
        data = fixture()
        for case in data["cases"].values():
            case["fields"]["halo"] = dict(inward_m_s2=[[1.,3.]],median_m_s2=[2.])
            case["coarse_cdm"] = dict(baryons_plus_finest_cdm=dict(
                inward_m_s2=[[3.,1.]],median_m_s2=[2.]))
        row = partial_removal(data["cases"], np.array([True]), np.log10([[2.1]]),
                              np.zeros(1),steps=1)["base"]["ring_order"][0]
        item = row["qumond_comparisons"][0]
        self.assertLess(item["gap_bounds_dex"][0],0.)
        self.assertGreater(item["sampled_extrema_dex"][0],0.)
        self.assertEqual(item["status"],"unresolved")
