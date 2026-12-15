import json
import unittest

import numpy as np

from ngc2403_table2_mesh import audit_bends


class TableMesh(unittest.TestCase):
    def setUp(self):
        offsets = [[s,c] for s in (-.15,0,.15) for c in (-.11,0,.11)]
        self.ref = dict(inner_kpc=[1,2,3],outer_kpc=[4,5,6],weights=[1,-2,1,-1,2,-1],
                        halo_offsets_dex=offsets,qumond_dex=[.04],nfw_dex=[[.03]*9])
        self.pair = dict(self.ref,qumond_dex=[.04,.02],nfw_dex=[[.03]*9,[.01]*9])

    def test_common_drift(self):
        result = audit_bends(self.pair,self.ref,.02)
        json.dumps(result,allow_nan=False)
        np.testing.assert_allclose(result["matched_gap_over_diagonal"],.5)
        np.testing.assert_allclose(result["gap_change_dex"],0.,atol=1e-14)
        self.assertFalse(any(result["same_sign_by_halo"]))
        np.testing.assert_allclose(result["crossed_min_dex"],-.01)
        np.testing.assert_allclose(result["crossed_max_dex"],.03)

    def test_no_halo_mixing(self):
        self.pair["nfw_dex"][0][3] = self.ref["nfw_dex"][0][3] = .05
        self.pair["nfw_dex"][1][3] = .06
        result = audit_bends(self.pair,self.ref,.02)
        self.assertTrue(result["same_sign_by_halo"][3])
        self.assertFalse(result["same_sign_by_halo"][4])
        self.assertAlmostEqual(result["crossed_max_dex"][3],-.01)

    def test_changed_baseline_or_design(self):
        for key,value in (("weights",[0]*6),("qumond_dex",[.042]),("nfw_dex",[[.05]*9])):
            with self.subTest(key=key),self.assertRaises(AssertionError):
                audit_bends(self.pair,dict(self.ref,**{key:value}),.02)
        with self.assertRaises(ValueError):
            audit_bends(self.pair,self.ref,0.)
