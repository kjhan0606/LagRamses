import json
import unittest

import numpy as np

from ngc2403_bend_data import observation
from rar_shared_ring_box import minimize_residual, model_contact, shared_box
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

    def test_two_model_contact(self):
        # Both predictions receive their own interval of possible measurements.
        w = np.array(observation(np.arange(50.,56.),np.ones(6))["weights"])
        for gap in (0.,1.e-9,.03,-.05):
            result = model_contact(w[None,:],[gap])
            f = result["fractional_speed_contact"]
            self.assertAlmostEqual(f,np.tanh(abs(gap)*np.log(10)/16),places=13)
            self.assertAlmostEqual(8*np.log10((1+f)/(1-f)),abs(gap),places=13)

    def test_shared_threshold(self):
        # The two successive differences require a total change twice the individual gap.
        w = np.array([[1.,-1.,0.],[0.,1.,-1.]])
        gap = np.array([.02,.02])
        fit = model_contact(w,gap)
        x = np.array(fit["ring_difference_dex"])
        np.testing.assert_allclose(w@x,gap)
        f = fit["fractional_speed_contact"]
        self.assertAlmostEqual(f,np.tanh(.02*np.log(10)/4))
        self.assertGreater(f,fit["strongest_single_contact"])
        # Reconstruct two bounded fractional-error patterns producing identical observations.
        center = np.log10(1-f*f)
        b1,b2 = center-x/2,center+x/2
        self.assertLessEqual(np.max(abs(10**(np.array([b1,b2])/2)-1)),f+1.e-14)
        np.testing.assert_allclose(gap+w@b1,w@b2)
        repeat = np.vstack((w,w.sum(axis=0)))
        self.assertAlmostEqual(model_contact(repeat,[.02,.02,.04])["fractional_speed_contact"],f)
        with self.assertRaises(ValueError):
            model_contact(repeat,[.02,.02,.05])
