import unittest
import numpy as np
from scipy.optimize import lsq_linear
from ddo133_covariance import fit,R


class Tests(unittest.TestCase):
    def test_direct(self):
        rng = np.random.default_rng(41)
        y,b = rng.normal(size=(15,6)),rng.normal(size=(4,6))
        c = .6**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
        lim = np.array([5.,5.,1.,1.])
        d,a = fit(y,b,c,lim)
        w = np.linalg.inv(np.linalg.cholesky(c))
        design = w@np.vstack([b,np.ones(6),np.log(R)]).T
        l = np.r_[lim,np.inf,np.inf]
        for row,expected in zip(y,d):
            result = lsq_linear(design,-w@row,bounds=(-l,l),tol=1.e-13)
            self.assertAlmostEqual(np.linalg.norm(result.fun),expected,places=7)
        z = y+3.*np.log(R)-1.
        np.testing.assert_allclose(fit(z,b,c,lim)[0],d,atol=1.e-10)


if __name__=="__main__":
    unittest.main()
