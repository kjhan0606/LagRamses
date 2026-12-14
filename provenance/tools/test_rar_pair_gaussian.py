import math
import unittest
from copy import deepcopy

from rar_one_pair import freeze,fingerprint
from rar_pair_gaussian import forecast,probability,rates
from test_rar_one_pair import inputs


class Gaussian(unittest.TestCase):
    def setUp(self):
        self.data,simple = inputs()
        self.lock = freeze(self.data)
        self.h = {k:simple.tolist() for k in self.data["cases"]}
        self.family = dict(provenance="fixture",lock_sha256=fingerprint(self.lock),models={"one":self.h})

    def test_shared_not_independent(self):
        for scale in (1.,2.):
            out = forecast(self.data,self.lock,self.family,scale)
            expected = math.erf(1/(scale*math.sqrt(2)))
            self.assertAlmostEqual(out["qumond"]["qumond"],expected)
            self.assertAlmostEqual(out["halo"]["one"]["halo"],expected)
            self.assertEqual(out["zero_residual"],out["halo"]["one"])
            self.assertAlmostEqual(sum(out["qumond"].values()),1.)

    def test_union_and_tail(self):
        self.assertAlmostEqual(probability([(-1,0),(0,1),(-.5,.3),(3,1)]),math.erf(1/math.sqrt(2)))
        self.assertGreater(probability([(10,11)]),0.)
        self.assertEqual(probability([(-11,-10)]),probability([(10,11)]))
        self.family["models"]["duplicate"] = deepcopy(self.h)
        out = forecast(self.data,self.lock,self.family)
        self.assertAlmostEqual(out["halo"]["one"]["halo"],math.erf(1/math.sqrt(2)))

    def test_no_switching(self):
        choice = dict(qumond_residual_dex=dict(a=8.,b=8.))
        pred = dict(half_width_dex=1.,passes_supplied_family=True,
                    halo_residual_dex={"first":dict(a=0.,b=3.),"second":dict(a=3.,b=0.)})
        out = rates(choice,pred,dict(a=0.,b=0.),1.)
        self.assertEqual(out["halo"],0.)
        self.assertGreater(out["qumond"],0.)

    def test_abstention_and_lock(self):
        self.family["models"]["same"] = {k:v["qumond_m_s2"] for k,v in self.data["cases"].items()}
        out = forecast(self.data,self.lock,self.family)
        self.assertEqual(out["qumond"]["abstain"],1.)
        self.data["error_multiplier"] = 2.
        with self.assertRaises(ValueError):
            forecast(self.data,self.lock,self.family)
        for case in self.data["cases"].values():
            case["qumond_m_s2"] = self.h["base"]
        self.assertEqual(forecast(self.data,freeze(self.data),None)["abstain"],1.)
