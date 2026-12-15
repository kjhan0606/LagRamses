import unittest
import numpy as np

from ddo133_joint import selection, R, bends, closest, summaries


class JointTest(unittest.TestCase):
    def test_cuts(self):
        self.assertEqual(len(selection(1.,33.)),20)
        self.assertEqual(len(selection(1.85,22.)),4)
        self.assertEqual(len(selection(1.85,33.)),0)

    def test_radial_interpolation(self):
        idx = selection(1.,33.)
        np.testing.assert_allclose(bends(idx, np.stack([R**.1,3.e-11*R**-2])),0.,atol=4.e-15)
        a = R.copy()
        a[idx[0,1]] *= 10**.17
        self.assertAlmostEqual(bends(idx,a)[0],.17)
        a[idx[0,1]] = -1
        with self.assertRaises(ValueError):
            bends(idx,a)

    def test_one_pair_for_all_bends(self):
        q = np.array([[0.,0.],[1.,2.]])
        h = np.array([[0.,2.],[1.,0.]])
        paired = np.eye(2,dtype=bool)
        both = closest(q,h,paired)
        free = closest(q,h,np.ones_like(paired))
        self.assertEqual(abs(both[3]).max(),2.)
        self.assertEqual(abs(free[3]).max(),1.)
        self.assertEqual(free[4].max(),0.)

    def test_mean_and_median(self):
        f = np.ones((2,15,64))*2.
        f[0,:,20:] = 1.
        f[1] = f[0]+np.cos(2*np.pi*np.arange(64)/64)
        out,_ = summaries(f)
        self.assertGreater(abs(out[1,0]-out[2,0]),.01)
        f[1] += .1
        with self.assertRaises(AssertionError):
            summaries(f)


if __name__=="__main__":
    unittest.main()
