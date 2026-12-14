import json
import unittest
import numpy as np

from rar_continuous_halo import bound, continuous, dm_v2, halo_structure, design


class HaloTest(unittest.TestCase):
    def setUp(self):
        self.r = np.arange(1.,10.)
        self.b = 500+100*self.r
        self.pairs = [dict(inner_kpc=[1,2,3],outer_kpc=[4,5,6]),
                      dict(inner_kpc=[4,5,6],outer_kpc=[7,8,9])]
        self.w = design(self.r,self.pairs,balance=True)
        self.domain = (1.e10,1.e11)

    def speed(self,m,d):
        return np.sqrt(self.b+dm_v2(self.r,m,*halo_structure(m,d)))

    def test_off_grid_match(self):
        q = self.speed(2.361e10,.037)
        row = bound(self.r,self.b,q,self.w,self.domain,cells=24)
        self.assertEqual(row["lower_dex"],0.)
        self.assertGreater(row["upper_dex"],0.)
        self.assertEqual(row["single_bend_crossings"],[True,True])

    def test_separated(self):
        q = self.speed(2.361e10,.037)
        q[1] *= 1.1
        m,d = np.meshgrid(np.geomspace(*self.domain,129),np.linspace(-.11,.11,129))
        scan = self.speed(m[...,None],d[...,None])
        optimum = np.min(np.max(abs(2*np.log10(q/scan)@self.w.T),axis=2))
        row = bound(self.r,self.b,q,self.w,self.domain,cells=32)
        self.assertGreater(row["lower_dex"],0.)
        self.assertLessEqual(row["lower_dex"],optimum)
        self.assertLessEqual(optimum,row["upper_dex"]+1e-14)
        speed = self.speed(row["witness_mass_msun"],row["witness_offset_dex"])
        np.testing.assert_allclose(row["witness_gap_dex"],self.w@(2*np.log10(q/speed)),atol=1e-14)

    def test_family(self):
        group = []
        for m in self.domain:
            rv,c = halo_structure(m,0.)
            group.append(dict(dmo_m200c_msun=m,concentration_offset_dex=0.,r200c_kpc=rv,c200c=c))
        q = self.speed(1e10,0)
        result = continuous(self.r,self.b,q,self.pairs,dict(mock=group))
        json.dumps(result,allow_nan=False)
        self.assertLess(result["mock"]["upper_dex"],1.e-12)
        self.assertIsNone(continuous(self.r,self.b,q,[],{}))
        with self.assertRaises(ValueError):
            bound(100*self.r,self.b,q,self.w,self.domain)

    def test_individual_crossings_need_not_share_a_halo(self):
        m,d = np.meshgrid(np.geomspace(*self.domain,17),np.linspace(-.11,.11,17))
        bends = 2*np.log10(self.speed(m[...,None],d[...,None]))@self.w.T
        low, high = bends.min(axis=(0,1)), bends.max(axis=(0,1))
        target = low + np.array([.02,.98])*(high-low)
        q = 10**(.5*np.linalg.lstsq(self.w,target,rcond=None)[0])
        result = bound(self.r,self.b,q,self.w,self.domain)
        self.assertEqual(result["single_bend_crossings"],[True,True])
        self.assertGreater(result["lower_dex"],0.)
