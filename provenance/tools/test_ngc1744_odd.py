import unittest

import numpy as np

from ngc1744_forces import RADII, PHI, relative
from ngc1744_odd import MODELS, odd_features


def fields(bump):
    data = {}
    for morph in ("resolved","circular"):
        for i,model in enumerate(MODELS):
            pair = np.zeros((2,len(RADII),64))
            pair[0] = (2+.3*np.cos(PHI)+.4*np.sin(2*PHI))*1e-10
            if model == "nfw":
                pair[0] += (1e-10/RADII)[:,None]
            if model == "qumond" and morph == "resolved":
                pair[0,6,np.arange(-5,6)] += bump
            name = morph+"_"+model
            data[name] = pair
            data[name+"_relative"] = relative(pair,np.array([i,-2*i])*1e-11)
    return data


class OppositeTest(unittest.TestCase):
    def test_spherical_and_translation_null(self):
        rows = list(odd_features(RADII,fields(0.)))
        self.assertEqual(len(rows),18)
        for row in rows:
            self.assertLess(abs(row["excess_over_nfw_m_s2"]),1e-23)
            self.assertGreater(row["max_side_gbar_mismatch_dex"],0)

    def test_signed_bump(self):
        rows = list(odd_features(RADII,fields(-3e-12)))
        self.assertAlmostEqual(rows[4]["excess_over_nfw_m_s2"],-3e-12,delta=1e-23)
        self.assertAlmostEqual(rows[4]["excess_over_local_m_s2"],-3e-12,delta=1e-23)
        self.assertLess(abs(rows[13]["excess_over_nfw_m_s2"]),1e-23)

    def test_break_null(self):
        for keys in (("resolved_local_relative",),("resolved_nfw","resolved_nfw_relative")):
            data = fields(0.)
            for name in keys:
                data[name][0,6,0] += 1e-11
            with self.assertRaises(AssertionError):
                list(odd_features(RADII,data))

    def test_systemic_offset_by_direct_projection(self):
        from ngc1744_odd import velocity_proxies, sides, M_PER_KPC, contrast_weights
        radial = fields(0.)["resolved_nfw"][0]
        radius = RADII[:,None]*M_PER_KPC
        speed = np.sqrt(radial*radius)
        projection = np.sin(np.deg2rad(62))*np.cos(PHI)
        derivative, summed = velocity_proxies(RADII,radial)
        idx, w = contrast_weights(np.log10(RADII),2)
        for delta in (-2.,1.,3.):
            los = speed*projection - 1000*delta
            integrated = sides([los/1000]).sum(axis=0)
            np.testing.assert_allclose(integrated,summed-2*delta,atol=1e-12)
            np.testing.assert_allclose((integrated[idx]*w).sum(axis=1),(summed[idx]*w).sum(axis=1),atol=1e-12)
            recovered = np.divide(los,projection,out=np.zeros_like(los),where=abs(projection)>.7)
            plus, minus = sides([recovered**2/radius-radial])
            np.testing.assert_allclose(plus-minus,delta*derivative,rtol=1e-12,atol=1e-24)

    def test_uniform_angular_speed(self):
        data = fields(0.)
        for key,pair in data.items():
            pair[0] = RADII[:,None]*1e-11
        for row in odd_features(RADII,data):
            self.assertLess(abs(row["nfw_vsys_slope_m_s2_per_kms"]),1e-25)
            self.assertIsNone(row["nfw_equivalent_vsys_kms"])

    def test_no_speed_proxy_for_outward_force(self):
        data = fields(0.)
        for suffix in ("","_relative"):
            data["resolved_local"+suffix][0,6,32] -= 2e-10
        rows = list(odd_features(RADII,data))
        self.assertIsNone(rows[4]["local_vsys_slope_m_s2_per_kms"])
        self.assertIsNone(rows[4]["local_equivalent_vsys_kms"])
        self.assertIsNotNone(rows[4]["nfw_vsys_slope_m_s2_per_kms"])
        self.assertIsNotNone(rows[0]["local_vsys_slope_m_s2_per_kms"])
