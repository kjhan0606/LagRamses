import json
import unittest

import numpy as np

from ddo52_octant_beam import leakage, measure, symmetric_enclosure
from ddo52_vector_grid import four_diameters, alternating_bend, PRIMARY


class OctantBeam(unittest.TestCase):
    def setUp(self):
        self.a = np.arange(1,53)*4.5
        self.r = self.a*.05
        self.b = np.random.default_rng(52).uniform(1,4,(52,64))*1e-12
        self.q = self.b*4
        self.halo = np.full(52,1.e-11)
        self.geom = dict(inclination_deg=55.1,pa_deg=6.5)
        self.beam = dict(beam_arcsec=[11.76084,7.14528],beam_pa_deg=72.92)

    def run_case(self,factor=1,dipole=0.,cutoff=3.5):
        row = measure(self.a,self.r,self.b,self.q,self.halo,self.geom,self.beam,factor,dipole,cutoff)
        json.dumps(row,allow_nan=False)
        return row

    def test_point_limit(self):
        self.beam["beam_arcsec"] = [.01,.01]
        row = self.run_case()
        use = np.isin(self.a,PRIMARY)
        octants = four_diameters(self.r[use],55.1,self.b[use,::8],self.q[use,::8])
        np.testing.assert_allclose(row["qumond_minus_halo_kms"],alternating_bend(PRIMARY,octants),
                                   atol=1.e-12)
        np.testing.assert_allclose(row["leakage_per_kms"][:2],0,atol=1.e-12)
        self.assertGreater(row["leakage_per_kms"][2],.5)

    def test_sphere_and_leakage(self):
        self.q = self.b+self.halo[:,None]
        for n in (1,2,4,8):
            row = self.run_case(n)
            self.assertAlmostEqual(row["gap_kms"],0)
            lo,hi = row["qumond_minus_halo_kms"]
            self.assertTrue(lo<=0<=hi)
            l1,l2,_ = row["leakage_per_kms"]
            self.assertGreater(l1,1.e-4)
            self.assertLess(l2,1.e-12)
        row = self.run_case(2,.2,3.)
        self.assertNotIn("qumond_minus_halo_kms",row)
        self.assertGreater(row["leakage_per_kms"][1],1.e-5)
        self.assertAlmostEqual(row["gap_kms"],0)

    def test_enclosure_and_coefficient_norm(self):
        rng = np.random.default_rng(1)
        theta = np.arange(64)*np.pi/32
        p = .8*np.cos(theta)
        w = np.tile(rng.normal(size=(52,32)),(1,2))
        scale = np.sqrt(self.r)
        lo,hi = symmetric_enclosure(w,self.b,p,scale)
        for _ in range(10):
            h = rng.uniform(0,1.e-10,(52,1))
            value = np.sum(w*p*scale[:,None]*np.sqrt(self.b+h))
            self.assertTrue(lo<=value<=hi)
        w[0,0] += .1
        with self.assertRaises(AssertionError):
            symmetric_enclosure(w,self.b,p,scale)
        modes = np.stack([p*np.cos(theta),p*np.sin(theta),.8*np.sin(theta)*np.cos(theta),
                          .8*np.sin(theta)**2])
        coeff = w@modes.T
        coeff /= np.linalg.norm(coeff,axis=1)[:,None]
        self.assertAlmostEqual(np.sum(w*(coeff@modes)),leakage(w,theta,np.arcsin(.8),1))

    def test_support(self):
        with self.assertRaises(ValueError):
            self.run_case(cutoff=5)
        self.q[7,16] = -1.e-11
        self.assertEqual(self.run_case()["status"],"nonpositive_qumond")
