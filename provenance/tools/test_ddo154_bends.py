import json
import unittest
from itertools import product
from unittest.mock import patch
import numpy as np

from ddo154_bends import analyze


class MatchedBends(unittest.TestCase):
    def setUp(self):
        self.r = np.arange(1.,7.)
        self.data = self.r, np.full(6,40.), np.ones(6)
        self.grids = ((64,256),(64,512),(64,1024),(128,1024))
        self.fields = {k:(20*np.sqrt(self.r),np.full(6,40.)) for k in product((.2,.65),self.grids)}
        self.halos = {name:[dict(dmo_m200c_msun=1.,r200c_kpc=1.,c200c=1.,
                                 stellar_offset_dex=x,concentration_offset_dex=y)
                            for x,y in product((-.15,0,.15),(-.11,0,.11))] for name in ("a","b")}

    def evaluate(self):
        with patch("ddo154_bends.dm_v2",return_value=np.zeros_like(self.r)), patch(
                "ddo154_bends.continuous",return_value={}):
            result = analyze(self.data,self.fields,self.halos,self.grids)
        json.dumps(result,allow_nan=False)
        return result["common"]

    def test_intersection_not_union(self):
        for row in self.evaluate():
            self.assertEqual(row["rank"],1)
            self.assertFalse(row["common_pairs"][0]["same_sign_all"])
        vb, vq = self.fields[.65,(128,1024)]
        vb[4] *= 10**.02
        tight, loose = self.evaluate()
        self.assertEqual((tight["union_count"],tight["rank"],loose["rank"]),(1,0,1))
        self.assertAlmostEqual(loose["common_pairs"][0]["max_abs_offset_dex"],.04)
        vb[4] *= 2
        self.assertTrue(all(not s["common_pairs"] for s in self.evaluate()))

    def test_order_and_missing_field(self):
        for vb,vq in self.fields.values():
            vq[4] *= 1.2
        self.assertTrue(self.evaluate()[0]["common_pairs"][0]["same_sign_all"])
        self.fields[.2,(64,256)][1][4] = 20.
        self.assertFalse(self.evaluate()[0]["common_pairs"][0]["same_sign_all"])
        self.fields.popitem()
        with self.assertRaisesRegex(ValueError,"Incomplete"):
            self.evaluate()
