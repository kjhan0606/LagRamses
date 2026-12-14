import unittest
import numpy as np

from ngc1744_matching import contrasts, summarize
from ngc1744_odd import odd_features
from ngc1744_rar import RADII, empirical_rar
from test_ngc1744_odd import fields


class MatchingTest(unittest.TestCase):
    def test_hidden_asymmetry(self):
        data = fields(0.)
        for values in data.values():
            values[0] = 1e-10
        for model in ("newton","nfw"):
            data["resolved_"+model][0,6,:2] = [0.5e-10,1.5e-10]
        data["resolved_qumond"][0] = empirical_rar(data["resolved_newton"][0])
        for model in ("newton","nfw","qumond"):
            data["resolved_"+model+"_relative"] = data["resolved_"+model].copy()
        self.assertAlmostEqual(list(odd_features(RADII,data))[4]["max_side_gbar_mismatch_dex"],0)
        rows = list(summarize({"test":list(contrasts(data))}))
        self.assertEqual(len(rows),36)
        row = rows[4]
        self.assertAlmostEqual(row["max_ray_mismatch_dex"],np.log10(2))
        self.assertFalse(row["all_matched_005"])
        self.assertLess(row["empirical_minus_newton_max_m_s2"],0)
        self.assertEqual(row["qumond_minus_empirical_max_m_s2"],0)
        self.assertTrue(rows[22]["all_matched_003"])
        data["resolved_newton"][0,6,0] = 0.
        invalid = list(summarize({"test":list(contrasts(data))}))[4]
        self.assertEqual(invalid["valid"],0)
        self.assertFalse(invalid["all_matched_003"])

    def test_missing_and_threshold(self):
        key = ("resolved","raw",1.,2.,3.)
        one = [(key,(.04,1.,2.,3.))]
        two = [(key,(None,None,None,-1.))]
        row, = summarize(dict(a=one,b=two))
        self.assertEqual(row["valid"],1)
        self.assertEqual(row["matched_005"],1)
        self.assertFalse(row["all_matched_005"])
        self.assertIsNone(row["qumond_minus_empirical_same_sign"])
        self.assertFalse(row["qumond_minus_nfw_same_sign"])
        row, = summarize(dict(a=one))
        self.assertTrue(row["all_matched_005"])
        self.assertFalse(row["all_matched_003"])
        self.assertEqual(row["worst_scenario"],"a")
