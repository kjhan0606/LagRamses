import unittest
import numpy as np
from rar_marginal import dual, limits, scale_box, shape, vertices


class Marginal(unittest.TestCase):
    def test_dual(self):
        rng=np.random.default_rng(1626)
        for n in (4,7,12):
            x=np.log10(np.linspace(0.9,6,n))
            s=rng.uniform(.02,.11,n)
            for deg in (0,1,2):
                w,_=vertices(x,s,deg)
                for u in (np.ones(n),x**2,rng.normal(size=n)):
                    robust=np.max(abs(w@u))
                    self.assertAlmostEqual(robust,dual(x,s,u,deg),places=7)
                    # For any fixed contrast the sign-aligned rank-one noise saturates the bound.
                    z=w[abs(w@u).argmax()]
                    a=np.where(z<0,-s,s)
                    np.testing.assert_allclose(z@np.outer(a,a)@z,1.)
                    if deg==0:
                        self.assertAlmostEqual(robust,(abs(u[:,None]-u)/(s[:,None]+s)).max())
        with self.assertRaises(ValueError):
            vertices(x,np.zeros_like(s),2)

    def test_intervals(self):
        cases=np.array([[1,2,3],[2,3,4],[1,3,4],[2,2,3]],float)
        a,b,_,_=limits(cases[:1],cases[1:2],cases,np.array([[1,0,-1],[1,-2,1]]))
        np.testing.assert_allclose(a,[-3,-2])
        np.testing.assert_allclose(b,[-1,2])

    def test_exact_speeds(self):
        v=np.array([10.,30.,60.])
        e=np.array([1.,3.,6.])
        m=np.array([10.,30.,40.])
        self.assertAlmostEqual(scale_box(v,e,m)["inflation"],2.)
        self.assertAlmostEqual(scale_box(v,e,7*m)["inflation"],2.)
        self.assertAlmostEqual(scale_box(v,e,2*v)["inflation"],0.)
        self.assertAlmostEqual(shape(v,e,2*m),shape(v,e,m))
        with self.assertRaises(ValueError):
            scale_box(v,e,-m)
