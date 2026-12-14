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
