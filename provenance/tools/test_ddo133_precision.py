import unittest
import numpy as np
from scipy.special import ndtr

from ddo133_precision import GROUPS, R, selection, transform, least, precision


class IndependentBends(unittest.TestCase):
    def test_invariance_to_reused_rings(self):
        for cut in GROUPS.values():
            idx = selection(*cut)
            u,a,w = transform(idx)
            self.assertEqual(w.shape[0],len(u)-2)
            y = np.cos(3.*R[u])
            x = np.stack([np.ones_like(u),np.log(R[u])],axis=1)
            residual = y-x@np.linalg.lstsq(x,y,rcond=None)[0]
            self.assertAlmostEqual(np.linalg.norm(w@a@y),np.linalg.norm(residual))
            _,b,z = transform(np.vstack((idx,idx[0],idx[0])))
            self.assertAlmostEqual(np.linalg.norm(z@b@y),np.linalg.norm(residual))

    def test_scale_and_recovery(self):
        q = np.array([[0.,0.],[1.,1.]])
        h = np.array([[.75,1.],[0.,1.]])
        i,j,d = least(q,h,np.ones((2,2),bool))
        self.assertEqual((i,j,d),(1,0,.25))
        self.assertAlmostEqual(ndtr(d/(2*precision(d)["s90_dex"])),.9)


if __name__=="__main__":
    unittest.main()
