import unittest
import numpy as np
from scipy.integrate import quad
from ngc2403_dark_layers import fraction, minimum


class DarkLayers(unittest.TestCase):
    def test_equal_volume(self):
        for z in ((0,.5),(.5,1)):
            self.assertAlmostEqual(fraction(5.,1.,(2,4),z),1.5*(16-4)*.5/125)

    def test_direct_volume(self):
        for q in (.05,.4,1.):
            for a in (1.,2.5,7.,10.,40.):
                for lo in (0.,.5):
                    def volume(s):
                        return 3*s*max(0.,min(lo+.5,s,q*np.sqrt(max(a*a-s*s,0)/(1-q*q))
                                                  if q<1 else s)-lo)/(q*a**3)
                    expected = quad(volume,2,max(2,min(a,8)),epsabs=1.e-11,
                                    points=[np.sqrt(max(0,a*a-(q**-2-1)*z*z))
                                            for z in (lo,lo+.5)])[0]
                    self.assertAlmostEqual(fraction(a,q,(2,8),(lo,lo+.5)),expected,places=8)

    def test_optimum(self):
        r = minimum(np.array([[1.,2.]]),np.array([4.]),.5,np.array([3.]))
        self.assertAlmostEqual(r["minimum_msun"],3.75e9)
        self.assertAlmostEqual(r["ml"],.7)
