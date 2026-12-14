import json
import unittest

import numpy as np

from ddo52_axis_beam import experiment


class AxisBeam(unittest.TestCase):
    def setUp(self):
        self.a = np.arange(1,53)*4.5
        self.r = self.a*.05
        self.b = np.full((52,64),3.e-12)
        self.geom = dict(inclination_deg=55.1,pa_deg=6.5)
        self.beam = dict(beam_arcsec=[11.76084,7.14528],beam_pa_deg=72.92)

    def test_sphere_with_asymmetric_light(self):
        for n in (1, 2, 4, 8):
            fit = experiment(self.a,self.r,self.b,self.b+1.e-11,self.geom,self.beam,n,.2)
            json.dumps(fit,allow_nan=False)
            self.assertLess(fit["upper_kms"],1.e-7)
            self.assertLessEqual(fit["distinct_radii"],51*n+1)
            self.assertEqual(fit["apertures"],6)

    def test_odd_field_and_vanishing_beam(self):
        self.beam.update(beam_arcsec=[.01,.01])
        q = self.b+1.e-11
        q[15,0] += 4.e-12
        q[23,32] += 4.e-12
        fit = experiment(self.a,self.r,self.b,q,self.geom,self.beam,2)
        self.assertGreater(fit["cold_lower_kms"],1.)
        self.assertAlmostEqual(fit["lower_kms"],fit["cold_lower_kms"],delta=2.e-6)
        self.assertEqual(fit["distinct_radii"],3)

    def test_reject_missing_support(self):
        q = self.b.copy()
        q[15,0] = -1.e-11
        fit = experiment(self.a,self.r,self.b,q,self.geom,self.beam,2)
        self.assertEqual(fit["status"],"nonpositive_qumond")
        self.beam.update(beam_arcsec=[80.,80.])
        with self.assertRaises(ValueError):
            experiment(self.a,self.r,self.b,q,self.geom,self.beam,2)
