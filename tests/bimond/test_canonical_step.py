import unittest
import numpy as np

from canonical_step import advance
from rational_reference import solve
from verify_bimond_two_sector import deposit, interpolate


def static(t,x):
    return (1.,1.),np.zeros_like(x)


class CanonicalTest(unittest.TestCase):
    def test_two_clocks(self):
        # Exact ordinary x'= (4-t)*p/B, twin x'=((1+t)*(1+t^2)-t)/B.
        def geometry(t,x):
            shift = np.zeros_like(x)
            shift[1] = t
            return (4-t,1+t),shift

        def force(t,x):
            f = np.zeros_like(x)
            f[1] = 2*t
            return f

        errors = []
        for n in (4,8,16):
            x = np.full((2,1,3),.9)
            p = np.ones_like(x)
            for i in range(n):
                x,p = advance(x,p,i/n,1/n,force,geometry,box=2.)
            np.testing.assert_allclose(p[:,0,0],[1,2])
            self.assertAlmostEqual(x[0,0,0],(.9+3.5/2)%1.)
            errors.append((.9+(1+1/3+1/4)/2)%1.-x[1,0,0])
        np.testing.assert_allclose(np.array(errors[:-1])/errors[1:],4.,atol=1.e-11)

    def test_moving_sources(self):
        # Unequal CIC densities, ordinary and twin particles on different sides.
        x0 = np.array([[[.28,.34,.41]],[[.70,.66,.59]]])
        p0 = np.array([[[.11,.02,.03]],[[-.03,-.06,.01]]])
        def force(t,x):
            densities = [deposit(q,np.array([.01]),4) for q in x]
            solution = solve(*densities,.25,.01,tol=1.e-11)
            return np.stack([interpolate(x[0],solution.ordinary),interpolate(x[1],solution.twin)])

        states = []
        for n in (1,2,4):
            x,p = x0,p0
            h = .1/n
            for i in range(n):
                x,p = advance(x,p,i*h,h,force,static)
            states.append(np.stack([x,p]))
        change = np.linalg.norm(np.diff(states,axis=0).reshape(2,2,2,-1),axis=-1)
        self.assertTrue(np.all(change[1]>1.e-10))
        np.testing.assert_allclose(change[0]/change[1],4.,rtol=.08)
        for i in reversed(range(n)):
            x,p = advance(x,p,(i+1)*h,-h,force,static)
        np.testing.assert_allclose(x,x0,atol=5.e-14,rtol=0)
        np.testing.assert_allclose(p,p0,atol=5.e-14,rtol=0)

    def test_crossing_and_failure(self):
        x = np.full((2,1,3),.98)
        p = np.full_like(x,.4)
        def zero(t,x):
            return np.zeros_like(x)
        def shift(t,x):
            return (1.,1.),.01*np.sin(2*np.pi*x)
        y,q = advance(x,p,0.,.1,zero,shift)
        np.testing.assert_allclose(y,.02,rtol=0,atol=1.e-14)
        z,_ = advance(y,q,.1,-.1,zero,shift)
        np.testing.assert_allclose(z,x,rtol=0,atol=1.e-14)
        with self.assertRaises(ArithmeticError):
            advance(x,p,0.,.1,zero,lambda t,x: ((1.,1.),20*x))
        with self.assertRaises(ValueError):
            advance(x,p,0.,.1,zero,lambda t,x: ((1.,0.),x))
        with self.assertRaises(ValueError):
            advance(x,p,0.,.1,lambda t,x: np.full_like(x,np.nan),static)
