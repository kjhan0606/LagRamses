import unittest

import numpy as np

from check_qumond_three_steps import split, trend


class ThreeSteps(unittest.TestCase):
    def test_order_and_direction(self):
        w = np.array([.3,.7])
        v = np.array([[1.,2.,3.],[4.,5.,6.]])
        stats = trend(w,2+v,2+v/4,2+v/16)
        self.assertAlmostEqual(stats["apparent_order"],2.)
        self.assertAlmostEqual(stats["change_cosine"],1.)
        self.assertAlmostEqual(trend(w,v,0*v,v/4)["change_cosine"],-1.)
        self.assertIsNone(trend(w,v,v,v)["apparent_order"])

    def test_signed_cancellation(self):
        w = np.array([.2,.8])
        target = np.array([1.,-1.])
        terms = dict(cooling=2*target,transport=-target)
        r = split(w,target,terms)
        self.assertEqual(r["relative_closure"],0.)
        self.assertAlmostEqual(r["contributions"]["cooling"]["signed_share"],2.)
        self.assertAlmostEqual(r["contributions"]["transport"]["signed_share"],-1.)
        self.assertIsNone(split(w,0*target,terms)["relative_closure"])

    def test_ledger_distinguishes_cooling_from_transport_and_kick(self):
        from check_qumond_cosmo_step import record_energy
        ledger = {key:np.zeros(2) for key in ("transport","cooling","kicks","join")}
        v = np.array([1.,2.])
        record_energy(ledger,0,0,None,10*v,11*v,-2*v)
        record_energy(ledger,0,1,11*v,9*v,9*v,-2*v)
        record_energy(ledger,1,0,9*v,14*v,14*v,-3*v)
        record_energy(ledger,1,1,14*v,11.5*v,11.5*v,-3*v)
        for key,scale in dict(first_pre_kick=10,transport=5,cooling=-5,kicks=1,join=.5).items():
            np.testing.assert_array_equal(ledger[key],scale*v)
        np.testing.assert_array_equal(sum(ledger.values()),11.5*v)

    def test_archived_cooling_bound(self):
        import hashlib
        import json
        from pathlib import Path
        from check_qumond_three_steps import cooling_bound
        path = Path(__file__).resolve().parents[1]/"provenance/results/qumond_cosmo_paired_1747147/summary.json"
        raw = path.read_bytes()
        self.assertEqual(hashlib.sha256(raw).hexdigest(),
                         "7e39f8013cde4976390824abf61195a710a141ba08aaa04959d060583ee85db0")
        cases = json.loads(raw)
        change = cases["paired_step_gap_l2_code_units"]["internal_energy"]["gap_change"]
        bound = cooling_bound(cases,"","_half",change)
        self.assertAlmostEqual(bound["source_over_change_lower"],2.0833169,places=6)
        check = cooling_bound(cases,"","_half",change,whole_call=True)
        self.assertAlmostEqual(check["source_over_change_lower"],2.0833213,places=6)
        self.assertLess(bound["source_remainder_cosine_upper"],-.877)
        self.assertGreater(bound["remainder_norm_lower"],5.91e-16)
        self.assertIsNone(cooling_bound(cases,"","_half",1.)["source_remainder_cosine_upper"])
        calls = cases["qumond"]["thermal"]["calls"]
        last = calls.pop()
        for bad in ([],[calls[0]],[dict(last,owned_volume=.5)]):
            cases["qumond"]["thermal"]["calls"] = calls+bad
            with self.assertRaises(ValueError):
                cooling_bound(cases,"","_half",change)

    def test_external_response_at_common_times(self):
        from check_qumond_three_steps import external_contrasts
        weight = np.array([.4,.6])
        fields, zero = [], []
        for dt in [1.,.5,.25]:
            x = np.array([[1.,-1.,0.],[0.,0.,1.]])*(1+dt)
            fields.append((dict(force=x),dict(force=0*x)))
            zero.append(dict(force=3*x))
        result = external_contrasts(weight,fields,zero)["force"]
        self.assertAlmostEqual(result["imposed_minus_zero"]["trend"]["apparent_order"],1.)
        self.assertAlmostEqual(result["zero_minus_newton"]["comparisons"][0]["gap_cosine"],1.)
        for item in result["decomposition"]:
            self.assertAlmostEqual(item["relative_closure"],0.)
            self.assertAlmostEqual(item["contributions"]["zero_minus_newton"]["signed_share"],3.)
            self.assertAlmostEqual(item["contributions"]["imposed_minus_zero"]["signed_share"],-2.)
        with self.assertRaises(ValueError):
            external_contrasts(weight,fields,zero[:2])
