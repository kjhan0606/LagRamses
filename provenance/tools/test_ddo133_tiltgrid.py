import unittest
import numpy as np
from ddo133_tiltgrid import distances


class Angles(unittest.TestCase):
    def test_one_orientation_per_curve(self):
        v = np.zeros((5,48,19,6))
        v[:,:,0,:] = np.arange(5)[:,None,None]
        v[:,:,1:10,:] = np.arange(5)[:,None,None,None]+2.
        v[:,:,1,0] += 1.
        d = distances(v,slice(1,10),np.eye(6),False)
        np.testing.assert_allclose(d[:,1:],0.)
        np.testing.assert_allclose(d[:,0],1.)
        shared = distances(v,slice(1,10),np.eye(6),True)
        np.testing.assert_allclose(shared[:,1:],np.sqrt(24.))
        np.testing.assert_allclose(shared[:,0],np.sqrt(29.))


if __name__=="__main__":
    unittest.main()
