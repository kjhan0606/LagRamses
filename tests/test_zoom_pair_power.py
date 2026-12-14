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
