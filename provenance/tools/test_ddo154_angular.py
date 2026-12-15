import json
import unittest

import numpy as np

from ddo154_angular import apertures,audit


class Angular(unittest.TestCase):
    def sample(self,holes=(),sense=1):
        phi = np.tile(np.arange(64)*np.pi/32,7)
        rings = np.repeat(np.arange(7),64)
        keep = ~np.isin(np.arange(len(phi)),holes)
        phi,rings = phi[keep],rings[keep]
        inc = np.radians(67.9)
        r = 120+30*rings
        x,y = r*np.cos(phi),r*np.sin(phi)*np.cos(inc)
        axis = np.sin(inc)*np.cos(phi)
        selection = apertures(x,y,rings,1.)
        obs = 375+sense*(70*axis+11*np.sin(inc)*np.cos(7*phi)*(rings==3))
        matrix = np.eye(12)[rings+2]*axis[:,None]
        speed = np.full(12,70.)
        speed[5] += 5.
        model = dict(box_kpc=64,mesh=512,model="qumond",pressure=True,stream_kms=speed)
        w = np.diff(np.eye(7),n=2,axis=0)[2:4]
        halo = dict(model,model="halo",stream_kms=np.full(12,70.))
        result = audit(selection,obs,rings,axis,(matrix,None),dict(sense=sense,models=[model,halo]),w)
        json.dumps(result,allow_nan=False)
        return result

    def test_nested_phases(self):
        for sense in (-1,1):
            out = self.sample(sense=sense)
            self.assertEqual(out["status"],"complete")
            np.testing.assert_allclose(out["union"]["observed_kms"],70.)
            for j,row in enumerate(out["phases"]):
                self.assertAlmostEqual(row["systemic_kms"],375.)
                self.assertAlmostEqual(row["observed_kms"][3],70+11*np.cos(j*np.pi/4))
                np.testing.assert_allclose(row["observed_bend_shift_dex"],row["residual_shift_dex"][0],atol=1.e-12)
            self.assertEqual(out["qumond_halo_indices"],[(0,1)])
            self.assertTrue(out["phases"][0]["absolute_residual_order_reversal"][0][0])
            self.assertFalse(out["phases"][4]["absolute_residual_order_reversal"][0][0])
            self.assertTrue(out["phases"][0]["residual_sign_reversal"][0][0])
            self.assertFalse(out["phases"][4]["residual_sign_reversal"][0][0])

    def test_missing_pixels(self):
        out = self.sample([0,65])
        self.assertEqual(out["status"],"partial_coverage")
        self.assertEqual(out["union"]["directions_per_ring"],48)
        self.assertEqual(out["complete_phases"],list(range(2,8)))
        one = self.sample(range(7))
        self.assertNotIn("residual_shift_dex",one["phases"][0])
        self.assertEqual(self.sample(range(8))["status"],"no_complete_phase")
