import unittest
import numpy as np
from scipy.optimize import lsq_linear
from ddo133_contrast import R, profile, detrend


class Projection(unittest.TestCase):
    def test_bounds(self):
        l = np.eye(6)[:2]
        y = np.array([[2.,-3.,0.,0.,0.,0.],[-9.,6.,1.,2.,2.,2.]])+3.*np.log(R)
        for limit,a,res,c in profile(y,l):
            if limit>0:
                for j,row in enumerate(y):
                    opt = lsq_linear(detrend(l).T,-detrend(row),bounds=(-limit,limit))
                    np.testing.assert_allclose(opt.fun,res[j],atol=1.e-8)
            else:
                np.testing.assert_allclose(res,detrend(y))
        np.testing.assert_allclose(a[0],[-2.,3.],atol=1.e-11)
        with self.assertRaises(ValueError):
            list(profile(y,np.ones_like(l)))


if __name__=="__main__":
    unittest.main()
