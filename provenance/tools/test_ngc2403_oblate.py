import unittest
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from ngc2403_oblate import kernel, solve


class Oblate(unittest.TestCase):
    def test_sphere(self):
        s = np.array([1.,2.,5.])
        h = np.array([.25,.5])
        x = s[:,None]/s
        expected = np.minimum(x,x**-2)
        p = np.vstack((np.ones_like(s),h[:,None]/s))
        np.testing.assert_allclose(kernel(s,h,s,1.),(p[:,:,None]*expected).reshape(-1,3))

    def test_integral(self):
        for q in (.1,.6,.8):
            for a in (1.,4.,16.):
                for i,z in enumerate((0.,.5)):
                    R = np.sqrt(4.-z*z)
                    def edge(t):
                        return R**2/(a*a+t) + z*z/((a*q)**2+t)-1.
                    start = brentq(edge,0.,10.) if edge(0)>0 else 0.
                    def integrand(t):
                        x,w = a*a+t,(a*q)**2+t
                        return 1.5*a*a*(z if i else R)/(x*np.sqrt(w)*(w if i else x))
                    target = quad(integrand,start,np.inf,epsabs=1e-13,epsrel=1e-11)[0]
                    self.assertAlmostEqual(kernel([2.],[.5],[a],q)[i,0],target,places=10)

    def test_known_mixture(self):
        s,h = np.array([1.,2.,4.,8.]),[.25,.5]
        sphere = kernel(s,h,s,1.)
        mix = np.hstack((sphere,kernel(s,h,s,.4)))
        low = np.zeros((3,4))
        target = (mix[:,1]+mix[:,6]).reshape(3,4)*1.e-11
        self.assertGreater(solve(target,low,low,sphere)["error_m_s2"],1.e-13)
        self.assertLess(solve(target,low,low,mix)["error_m_s2"],1.e-19)
