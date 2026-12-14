import json
import unittest

import numpy as np

from ngc2403_bend_data import observation
from rar_shared_ring_box import minimize_residual, shared_box
from rar_zoom_equal_gbar import design


class SharedBox(unittest.TestCase):
    def test_known_minimum(self):
        # Separate rows permit x=1 and x=-1. Sharing the same x costs exactly one.
        result = minimize_residual([[1],[1]], [1,-1], [-1], [1])
        self.assertEqual(result["status"],"incompatible")
        self.assertEqual(result["separate_floor_dex"],0)
        self.assertAlmostEqual(result["lower_dex"],1.)
        self.assertAlmostEqual(result["upper_dex"],1.)

    def test_opposing_adjustments(self):
        rows = []
        for start in (1.,6.):
            r = np.arange(start,start+6)
            p = dict(inner_kpc=r[:3].tolist(),outer_kpc=r[3:].tolist())
            w = design(r,[p],balance=True)[0]
            obs = observation(10*np.sqrt(r),np.ones(6),radius=r,weights=w)
            lo,hi = obs["box_dex"]
            # R=6 has opposite weights in the two rows. Equal endpoint choices conflict.
            rows.append(dict(observation=obs,qumond_dex=lo,nfw_dex=[lo,hi] if start==1 else [hi,lo]))
        fit = shared_box(rows)
        json.dumps(fit,allow_nan=False)
        self.assertEqual(len(fit["radii_kpc"]),11)
        self.assertLess(fit["qumond"]["separate_floor_dex"],1.e-12)
        # At the two lower endpoints the residuals are a*(u-x) and b*(x-l).
        a = -rows[0]["observation"]["weights"][-1]
        b = rows[1]["observation"]["weights"][0]
        lo, hi = 2*np.log10(1 + np.array([-1.,1.])/(10*np.sqrt(6.)))
        exact = a*b*(hi-lo)/(a+b)
        self.assertGreater(exact,1.e-5)
        for bound in ("lower_dex","upper_dex"):
            self.assertAlmostEqual(fit["qumond"][bound],exact,places=11)
        self.assertAlmostEqual(fit["qumond"]["witness_shift_dex"][5],(a*hi+b*lo)/(a+b),places=10)
        self.assertEqual([s["status"] for s in fit["nfw"]],["compatible"]*2)
        # A repeated measurement cannot increase the discrepancy.
        self.assertAlmostEqual(shared_box(rows+rows)["qumond"]["upper_dex"],fit["qumond"]["upper_dex"])
        rows[1]["observation"]["errors_km_s"][0] = 2.
        with self.assertRaisesRegex(ValueError,"Inconsistent"):
            shared_box(rows)

    def test_empty_and_one(self):
        self.assertIsNone(shared_box([]))
        obs = observation(np.arange(50.,56.),np.ones(6))
        fit = shared_box([dict(observation=obs,qumond_dex=obs["box_dex"][0]-.02,nfw_dex=[])])
        self.assertAlmostEqual(fit["qumond"]["lower_dex"],.02)
        self.assertAlmostEqual(fit["qumond"]["separate_floor_dex"],.02)
