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
        self.assertGreater(result["speed_contact"]["fraction_lower"],0.)

    def test_joint_speed_enclosure(self):
        q = self.speed(2.361e10,.037)
        q[1] *= 1.1
        result = bound(self.r,self.b,q,self.w,self.domain,cells=32)
        contact = result["speed_contact"]
        self.assertGreaterEqual(contact["fraction_lower"],np.tanh(np.log(10)*result["lower_dex"]/16)-1e-12)
        self.assertEqual(contact["fraction_upper"],contact["sampled_witness"]["fractional_speed_contact"])
        shifts = contact["sampled_witness"]["ring_difference_dex"]
        np.testing.assert_allclose(self.w@shifts,result["witness_gap_dex"],atol=1e-12)
        # Independent interior haloes cannot require less error than the reported lower bound.
        from rar_shared_ring_box import model_contact
        for m,d in ((2.1e10,-.067),(5.34e10,.054),(9.7e10,.103)):
            gap = self.w@(2*np.log10(q/self.speed(m,d)))
            self.assertLessEqual(contact["fraction_lower"],model_contact(self.w,gap)["fractional_speed_contact"]+1e-12)

    def test_scalar_crossing(self):
        q = self.speed(2.361e10,.037)
        contact = bound(self.r,self.b,q,self.w[:1],self.domain,cells=24)["speed_contact"]
        self.assertTrue(contact["scalar_crossing"])
        self.assertEqual(contact["fraction_upper"],0.)
        self.assertGreater(contact["sampled_witness"]["fractional_speed_contact"],0.)

    def test_full_speed_retains_normalization_on_same_support(self):
        group = []
        for m in self.domain:
            rv,c = halo_structure(m,0.)
            group.append(dict(dmo_m200c_msun=m,concentration_offset_dex=0.,r200c_kpc=rv,c200c=c))
        q = 3*self.speed(1e10,0)
        q[-1] *= 10  # Outside the first bend. Must not improve the full speed test.
        result = continuous(self.r,self.b,q,self.pairs[:1],dict(mock=group))["mock"]
        full = result["same_rings_full_speed"]
        self.assertEqual(full["radii_kpc"],self.r[:6].tolist())
        self.assertTrue(result["strict_information_loss"])
        self.assertLess(result["speed_contact"]["fraction_upper"],1e-12)
        self.assertGreater(full["speed_contact"]["fraction_lower"],0.)
        v = self.speed(full["witness_mass_msun"],full["witness_offset_dex"])[:6]
        self.assertAlmostEqual(full["speed_contact"]["fraction_upper"],max(abs(q[:6]-v)/(q[:6]+v)))

    def test_correlated_distances(self):
        from rar_continuous_halo import transforms, sensitivity
        covs = sensitivity(self.r,40+self.r,np.full(9,1.))
        np.testing.assert_allclose(*(np.diag(cov) for cov in covs.values()))
        w = np.vstack([self.w,self.w[0]])
        cov = covs["exponential_1kpc"]
        t = transforms(w,cov)
        self.assertEqual(len(t["bends"]),2)
        for matrix in t.values():
            np.testing.assert_allclose(matrix@cov@matrix.T,np.eye(len(matrix)),atol=1.e-12)
        diff = np.sin(self.r)*.01+.12
        precision = np.linalg.inv(cov)
        offset = (precision@diff).sum()/precision.sum()
        self.assertAlmostEqual(np.linalg.norm(t["free_scale"]@diff)**2,
                               (diff-offset)@precision@(diff-offset))
        self.assertAlmostEqual(np.linalg.norm(t["bends"]@diff)**2,
                               (w@diff)@np.linalg.pinv(w@cov@w.T)@(w@diff))
        with self.assertRaises(ValueError):
            transforms(w,np.ones((9,9)))

    def test_distance_bounds(self):
        from rar_continuous_halo import transforms, sensitivity
        covs = sensitivity(self.r,40+self.r,np.full(9,1.))
        q = self.speed(2.361e10,.037)
        q[1] *= 1.1
        result = bound(self.r,self.b,q,self.w,self.domain,cells=16,covariances=covs)
        for name,cov in covs.items():
            scores = result["conditional_distances"][name]
            previous = np.inf
            for key,t in transforms(self.w,cov).items():
                entry = scores[key]
                self.assertLessEqual(entry["upper"],previous+1.e-10)
                previous = entry["upper"]
                v = self.speed(entry["mass_msun"],entry["offset_dex"])
                self.assertAlmostEqual(np.linalg.norm(t@(2*np.log10(q/v))),entry["upper"])
                m,d = np.meshgrid(np.geomspace(*self.domain,65),np.linspace(-.11,.11,65))
                v = self.speed(m[...,None],d[...,None])
                fine = np.linalg.norm(2*np.log10(q/v)@t.T,axis=2).min()
                self.assertLessEqual(entry["lower"],fine+1e-12)
                self.assertLessEqual(fine,entry["upper"]+1e-12)

    def test_same_halo_partition_and_interior_bound(self):
        from rar_continuous_halo import sensitivity
        q = self.speed(2.361e10,.037)*np.exp(.09*self.r+.05*np.sin(self.r))
        w = np.vstack((self.w,self.w[0]))
        covs = sensitivity(self.r,40+self.r,np.ones(9))
        result = bound(self.r,self.b,q,w,self.domain,cells=24,covariances=covs)
        json.dumps(result,allow_nan=False)
        for name,cov in covs.items():
            info = result["same_halo_shape"][name]
            self.assertEqual(info["other_shape_rank"],6)
            self.assertTrue(info["shape_separated"])
            self.assertLess(info["upper_bend_share"],1.)
            inv = np.linalg.inv(cov)
            projected = inv-np.outer(inv.sum(axis=1),inv.sum(axis=1))/inv.sum()
            bend = w.T@np.linalg.pinv(w@cov@w.T)@w
            for row in result["conditional_distances"][name].values():
                v = self.speed(row["mass_msun"],row["offset_dex"])
                d = 2*np.log10(q/v)
                parts = row["same_halo_squared"]
                for key,p in (("normalization",inv-projected),("other_shape",projected-bend),("bends",bend)):
                    self.assertAlmostEqual(parts[key],d@p@d)
            m,c = np.meshgrid(np.geomspace(*self.domain,97),np.linspace(-.11,.11,97))
            d = 2*np.log10(q/self.speed(m[...,None],c[...,None]))
            ratios = ((d@bend)*d).sum(axis=-1)/((d@projected)*d).sum(axis=-1)
            self.assertLessEqual(ratios.max(),info["upper_bend_share"]+1.e-12)
            self.assertAlmostEqual(ratios[::4,::4].max(),info["sampled_max_bend_share"])

    def test_null_shape_and_complete_contrast_basis(self):
        q = 2*self.speed(1.e10,0.)
        w = np.diff(np.eye(9),axis=0)
        result = bound(self.r,self.b,q,w,self.domain,cells=8,covariances={"test":np.eye(9)})
        row = result["same_halo_shape"]["test"]
        self.assertFalse(row["shape_separated"])
        self.assertEqual(row["other_shape_rank"],0)
        self.assertEqual(row["upper_bend_share"],1.)
        best = result["conditional_distances"]["test"]["free_scale"]["same_halo_squared"]
        self.assertLess(best["bends"]+best["other_shape"],1.e-25)
        self.assertAlmostEqual(best["normalization"],9*np.log10(4.)**2)


    def test_joint(self):
        from rar_continuous_halo import joint_fit
        v = self.speed(10**10.5,0.)
        q = v.copy()
        q[1] *= 1.1
        cov = {"a":np.eye(len(v)),"b":np.eye(len(v))+.1}
        result = joint_fit(self.r,{"grid":(self.b,q)},v,self.w,cov,self.domain,16)
        json.dumps(result,allow_nan=False)
        self.assertEqual(result["shared"]["status"],"strict_improvement")
        self.assertEqual(len(result["shared"]["distances"]),2)
        tied = joint_fit(self.r,{"grid":(self.b,v)},v,self.w,cov,self.domain,16)
        self.assertEqual(tied["shared"]["status"],"unresolved")
        poor = joint_fit(self.r,{"grid":(self.b,v)},v,self.w,cov,(1.e12,2.e12),16)
        self.assertEqual(poor["shared"]["status"],"excluded")

    def test_disjoint_joint_halo(self):
        from rar_continuous_halo import joint_fit
        v = self.speed(1.e11,0.)
        b2 = v**2-dm_v2(self.r,1.e10,*halo_structure(1.e10,0.))
        q = v.copy()
        q[1] *= 1.001
        result = joint_fit(self.r,{"a":(self.b,q),"b":(b2,q)},v,self.w,
                           {"fixed":np.eye(len(v))},self.domain,32)
        self.assertEqual(result["shared"]["status"],"excluded")
        for fit in result["individual"].values():
            self.assertEqual(fit["status"],"strict_improvement")
