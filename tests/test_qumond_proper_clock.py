"""Closed-form matter-only clock and deliberately inconsistent SSP records."""
import unittest

import numpy as np

from check_qumond_cosmo_step import proper_clock


class ProperClockTest(unittest.TestCase):
    def setUp(self):
        self.a = np.array([.02,.020012,.020024])
        self.h = 67.
        self.unit = 3.08e24/(1e5*self.h)
        # In a matter-only flat background H0*t = 2/3*(a**1.5 - 1).
        self.t = 2./3*(self.a**1.5-1)
        self.age = np.diff(self.t)*self.unit/(365.25*86400*1.e9)

    def parse(self, times, ages, factor=1.):
        lines = [f"RAR_QUMOND_SSP_CLOCK_V1 {i} {times[i]} {times[i+1]} {a} {factor*a*a*self.unit} {ages[i]}"
                 for i,a in enumerate(self.a[1:])]
        return proper_clock("\n".join(lines),self.a,1.,0.,self.h)

    def test_analytic(self):
        result = self.parse(self.t,self.age)
        self.assertLess(result["max_relative_error"],1.e-8)
        self.assertAlmostEqual(result["integrated_gyr"],self.age.sum())

    def test_supercomoving_time_cannot_replace_proper_age(self):
        tau = 2*(1.-self.a**(-.5))
        with self.assertRaises(AssertionError):
            self.parse(tau,np.diff(tau)*self.unit/(365.25*86400*1.e9))

    def test_wrong_conversion(self):
        with self.assertRaises(AssertionError):
            self.parse(self.t,self.age*self.a[1:]**2)
        with self.assertRaises(AssertionError):
            self.parse(self.t,self.age,2.)
        with self.assertRaises(ValueError):
            proper_clock("",self.a,1.,0.,self.h)
