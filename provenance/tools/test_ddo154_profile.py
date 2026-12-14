import unittest
import numpy as np
from ddo154_profile import scores, observations, design, dm_v2
from rar_continuous_halo import halo_structure


class ProfileTest(unittest.TestCase):
    def setUp(self):
        self.table = np.zeros((26,12))
        self.table[:,0] = np.arange(15,391,15)
        self.table[:,[2,3,4,6,7]] = [40.,1.,9.,41.,2.]
        self.sample = np.arange(60,391,30)*4040*np.pi/648000, np.arange(12.)+30, np.ones(12)
        idx,self.cases = observations(self.sample,self.table)
        self.r = self.sample[0][idx]
        self.w = design(self.r,[dict(inner_kpc=self.r[j:j+3],outer_kpc=self.r[j+3:j+6])
                                for j in (0,1)],balance=True)
        self.group = []
        self.b = 100 + self.r*10
        for off in (-.15,0,.15):
            m = 1.e10*10**off
            rv,c = halo_structure(m,0.)
            self.group.append(dict(dmo_m200c_msun=m,r200c_kpc=rv,c200c=c,
                                   stellar_offset_dex=off,concentration_offset_dex=0.))
            if off==0:
                self.n = np.sqrt(self.b+dm_v2(self.r,m,rv,c))

    def test_rings_and_covariance(self):
        np.testing.assert_array_equal(self.cases["cb1989"][0],np.arange(32,39))
        for k,cov in self.cases["circular"][1].items():
            np.testing.assert_array_equal(cov,self.cases["rotation_fixed_cov"][1][k])
            self.assertFalse(np.array_equal(cov,self.cases["rotation"][1][k]))
        with self.assertRaises(AssertionError):
            observations((self.sample[0]*1.01,*self.sample[1:]),self.table)

    def test_known_halo(self):
        q = self.n.copy()
        q[2] *= 1.2
        results = scores(self.r,self.b,q,self.w,self.group,self.n,self.cases["circular"][1],cells=8)
        for group in results.values():
            for row in group.values():
                self.assertAlmostEqual(row["nominal_nfw"],0.)
                self.assertLess(row["fitted_nfw_minus_qumond"][1],0.)
                self.assertAlmostEqual(row["fitted_nfw"]["upper"],0.)

    def test_normalization_and_shape(self):
        v = 2*self.n.copy()
        v[3] *= 1.4
        results = scores(self.r,self.b,v/2,self.w,self.group,v,self.cases["circular"][1],cells=16)
        for group in results.values():
            self.assertGreater(group["full"]["qumond"],1.)
            self.assertAlmostEqual(group["free_scale"]["qumond"],0.)
            self.assertGreater(group["free_scale"]["fitted_nfw_minus_qumond"][0],0.)
