import unittest
import numpy as np
from sparc_matched import coefficients,interval


class Matches(unittest.TestCase):
    def test_polynomial(self):
        r = np.array([1.,1.5,2.,4.,5.,6.])
        w = coefficients(r)
        for k in range(3):
            self.assertAlmostEqual(w@np.log10(r)**k,0.)
        self.assertAlmostEqual(abs(w).sum(),4.)
        v = np.stack((r,r[::-1]))
        lo,hi,floor = interval(v,w)
        for t in np.linspace(0,1,401):
            val = w@np.log10((1-t)*v[0]+t*v[1])
            self.assertTrue(lo<=val<=hi and abs(val)>=floor)


if __name__=="__main__":
    unittest.main()
