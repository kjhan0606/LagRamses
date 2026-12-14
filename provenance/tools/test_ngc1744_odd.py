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
