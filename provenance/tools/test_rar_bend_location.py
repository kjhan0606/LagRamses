import unittest
from itertools import product

import numpy as np
from rar_bend_location import locate, windows, design
from rar_continuous_halo import halo_mesh


class Location(unittest.TestCase):
    def setUp(self):
        self.r = np.array([1.,1.4,2.,3.,4.,4.8,6.])
        self.w = design(self.r,[dict(inner_kpc=self.r[:3],outer_kpc=self.r[3:6]),
                                dict(inner_kpc=self.r[1:4],outer_kpc=self.r[4:])],balance=True)
        self.v = np.array([30.,45.,30.,30.,29.,30.,35.])
        self.b = np.full(7, 500.)

    def run_case(self, v, err):
        _,_,gap,env = halo_mesh(self.r,self.b,v,self.w,(1e10,4e10),8)
        return locate(self.r,self.w,v,v,np.full(7,err),gap,env)

    def test_dominance(self):
        for index, label in ((1,"inner"),(4,"outer")):
            for factor, sign in ((1.2,"up"),(.7,"down")):
                v = np.full(7,30.)
                v[index] *= factor
                output = self.run_case(v,.01)
                self.assertEqual(output["observed_box"]["dominant"][0],label+"_"+sign)
                self.assertEqual(output["qumond"]["dominant"][0],label+"_"+sign)
                self.assertIsNone(self.run_case(v,10.)["observed_box"]["dominant"][0])

    def test_tie_and_scale(self):
        v = np.array([30.,40.,30.,30.,40.,30.,35.])
        self.assertIsNone(self.run_case(v,.1)["observed"]["dominant"][0])
        np.testing.assert_allclose(self.run_case(v,.1)["observed_box"]["inner_outer_dex"],
                                   self.run_case(2*v,.2)["observed_box"]["inner_outer_dex"],atol=1e-13)

    def test_bounds(self):
        out = self.run_case(self.v,1.)
        _,m = windows(self.r,self.w)
        m = np.array([[1.,1.],[1.,-1.]]) @ m
        obs = np.array([m @ (2*np.log10(self.v+s)) for s in map(np.array,product((-1,1),repeat=7))])
        np.testing.assert_allclose(out["observed_box"]["sum_difference_dex"],
                                   np.stack((obs.min(0),obs.max(0)),axis=-1),atol=1e-13)
        _,_,gap,_ = halo_mesh(self.r,self.b,self.v,self.w,(1e10,4e10),51)
        sample = (2*np.log10(self.v)-gap)@m.reshape(-1,7).T
        bounds = np.array(out["nfw_domain"]["sum_difference_dex"]).reshape(-1,2)
        self.assertTrue(np.all((bounds[:,0]<=sample)&(sample<=bounds[:,1])))

    def test_malformed(self):
        with self.assertRaises(AssertionError):
            windows(self.r,-self.w)

    def test_integrated(self):
        from rar_pilot_curvature import analyze
        from rar_continuous_halo import sensitivity
        anchors = {"test":[dict(dmo_m200c_msun=m) for m in (1e10,4e10)]}
        err = np.ones(7)
        args = self.r,self.b,self.v,self.w,anchors,sensitivity(self.r,self.v,err)
        plain = list(analyze(*args,cells=8))
        extended = list(analyze(*args,cells=8,observed=(self.v,err)))
        for row in extended:
            self.assertEqual(row.pop("location"),self.run_case(self.v,1.))
        self.assertEqual(plain,extended)
