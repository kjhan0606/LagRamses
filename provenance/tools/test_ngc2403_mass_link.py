import unittest

import numpy as np

from ngc2403_mass_link import joint_fraction, required_anchor, compare, evaluate, models, halo_parameters, dm_v2


class MassLink(unittest.TestCase):
    def setUp(self):
        self.rows = a = np.zeros(64, dtype=[(k,float) for k in
                                           ("radius_kpc","vbar","vqumond","vobs")])
        r = a["radius_kpc"] = np.r_[np.linspace(1,9,42),np.linspace(10,21,22)]
        a["vbar"] = 60+10*np.sin(r)
        a["vobs"] = 130
        self.mass = 5e9
        a["vqumond"] = np.sqrt(a["vbar"]**2+dm_v2(r,*halo_parameters(self.mass,0.,-.06)))
        self.args = (a,np.array([.5,-1,.5,-.5,1,-.5]),[0,4,8,9,13,17])

    def test_match(self):
        out = compare(*self.args,self.mass)
        match, = [x for x in out["bracketed_matches"] if x["stellar_offset_dex"]==0]
        self.assertAlmostEqual(match["concentration_offset_dex"],-.06)
        self.assertAlmostEqual(match["nfw_outer_kms"],match["qumond_outer_kms"])

    def test_anchor(self):
        m = models(self.mass,3e9)
        self.assertEqual(m["disc_divided_by_1p06"],self.mass/1.06)
        a,b = [evaluate(*self.args,m[k],0,0) for k in ("fixed_kroupa","disc_direct")]
        self.assertEqual(a["qumond_outer_kms"],b["qumond_outer_kms"])
        self.assertLess(a["nfw_outer_kms"],b["nfw_outer_kms"])

    def test_bound(self):
        high = compare(*self.args,self.mass)["maximum_outer_residual"]["nfw_outer_kms"]
        for ds,dc,d,i in np.random.default_rng(42).uniform(
                [-.15,-.11,3.,60.],[.15,.11,3.32,66.],(20,4)):
            self.assertLessEqual(evaluate(*self.args,self.mass,ds,dc,d,i)["nfw_outer_kms"], high)

    def test_inverse(self):
        # Construct observations with a known zero at the bounding geometry.
        d = 3.32/3.16
        halo = halo_parameters(self.mass*d*d,-.15,.11)
        speed2 = self.rows["vbar"]**2*d + dm_v2(self.rows["radius_kpc"]*d,*halo)
        self.rows["vobs"] = np.sqrt(speed2)*np.sin(np.deg2rad(66))/np.sin(np.deg2rad(63))
        out = required_anchor(*self.args)
        self.assertAlmostEqual(out["anchor_msun_at_3p16"]/self.mass,1.)
        self.assertEqual(required_anchor(*self.args,upper=4e9)["status"],"above_interval")
        self.assertEqual(required_anchor(*self.args,lower=6e9)["status"],"below_interval")

    def test_joint_outer_limited(self):
        self.rows["vobs"] = 2*self.rows["vqumond"]
        result = joint_fraction(*self.args,self.mass,compare(*self.args,self.mass))
        self.assertTrue(result["nfw_bound_attained"])
        self.assertGreater(result["nfw_lower"],0)
        q = result["qumond_minimum"]
        self.assertAlmostEqual(q["fraction"],1-.5*np.sqrt(3.32/3.16)*
                               np.sin(np.deg2rad(66))/np.sin(np.deg2rad(63)))
        self.assertAlmostEqual(q["bend_gap_dex"],0.)

    def test_joint_bend_limited(self):
        self.rows["vobs"] = self.rows["vqumond"]
        self.rows["vobs"][4] *= 1.2
        bounds = compare(*self.args,self.mass)
        result = joint_fraction(*self.args,self.mass,bounds)
        q = result["qumond_minimum"]
        self.assertAlmostEqual(q["outer_shift"],0.)
        self.assertAlmostEqual(q["fraction"],np.tanh(np.log(1.2)/4))
        self.assertFalse(result["nfw_bound_attained"])
        with self.assertRaises(ValueError):
            joint_fraction(self.rows,self.args[1],[0,1,2,3,4,63],self.mass,bounds)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            compare(*self.args,np.nan)
        self.rows["radius_kpc"] *= 10
        with self.assertRaisesRegex(ValueError,"monotonicity"):
            compare(*self.args,self.mass)
