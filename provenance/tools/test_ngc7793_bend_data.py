import json
import unittest
from itertools import product

import numpy as np

from ngc7793_bend_data import compare, select


class Pilot(unittest.TestCase):
    def test_threshold_and_error_corners(self):
        r = np.array([1.,1.2,1.6,2.,2.5,3.])
        b = 400*r
        b[4] *= 10**.04
        v = np.linspace(45.,62.,6)
        q = 50*r**.25
        halos = np.stack([q, q*1.3])
        err = np.arange(1.,7.)
        result = compare(r,b,["A"]*6,q,halos,v,err)
        json.dumps(result,allow_nan=False)
        tight, loose = result["scan"]
        self.assertEqual((tight["rank"],loose["rank"]),(0,1))
        row, = loose["pairs"]
        np.testing.assert_allclose(row["qumond_minus_nfw_dex"],0,atol=1e-14)
        obs = row["observation"]
        bends = np.log10((v+err*np.array(list(product((-1,1),repeat=6))))**2/r)@obs["weights"]
        np.testing.assert_allclose(obs["box_dex"],[min(bends),max(bends)],atol=1e-14)
        mixed = compare(r,b,["A"]*3+["B"]*3,q,halos,v,err)["scan"][1]
        self.assertEqual((mixed["rank"],mixed["rejected_mixed"]),(0,1))

    def test_transition_in_skipped_ring(self):
        r = np.arange(1.,11.)
        rows = select(r,400*r,["A","B"]+["A"]*8)
        pair, = [p for p in rows if p["stride"]==2]
        self.assertIsNone(pair["tracer"])
        with self.assertRaises(ValueError):
            select(r[::-1],400*r,["A"]*10)

    def test_profile_support(self):
        from ngc7793_bend_data import H_ALPHA, profile_support
        r = np.arange(1.,10.)
        p = dict(inner_kpc=[1.,2.,3.],outer_kpc=[5.,6.,7.],tracer=H_ALPHA)
        labels = [H_ALPHA]*7+["HI"]*2
        used,w = profile_support(r,[p],labels)
        np.testing.assert_array_equal(used,[0,1,2,4,5,6])
        self.assertEqual(w.shape,(1,6))
        labels[3] = "HI"
        with self.assertRaises(ValueError):
            profile_support(r,[p],labels)
