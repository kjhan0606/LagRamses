"""Synthetic controls for the G451 base-cell path reconstruction."""
import unittest
import numpy as np
from g451_qpeak_origins import (HALF, PEAK, N, tile, region, points_for,
                                mask_membership, backtrace, assess, sampler)


def field(value=0.):
    return np.full((4,) + (2*HALF+1,)*3, float(value))


class Origin(unittest.TestCase):
    def test_subcell_weighting(self):
        rho = np.ones((2*HALF+1,)*3)
        rho[HALF,HALF,HALF] = 2.
        for r, n in ((2,33), (4,257)):
            for s in (1,4,8):
                x, w = points_for(rho, r, s)
                self.assertEqual(len(x), n*s**3)
                self.assertEqual(w.sum(), n+1)
                np.testing.assert_allclose(np.average(x,weights=w,axis=0), 0., atol=1.e-14)
                np.testing.assert_array_equal(np.floor(x+.5).astype(int).reshape(n,-1,3)[:,0], region(r))

    def test_mask_offset_orientation_and_wrap(self):
        mask = np.zeros((8,6,5),dtype=bool)
        mask[4,1,3] = True
        ref = np.array([0,0,0])
        p = np.array([[.5,-.25,.25], [.25,-.25,.25], [0.,100.,0.], [N+.5,-.25,.25]])
        np.testing.assert_array_equal(mask_membership(p,ref,mask,np.zeros(3),4), [1,0,0,1])
        np.testing.assert_array_equal(mask_membership(p,ref+5,mask,[20,20,20],4), [1,0,0,1])
        with self.assertRaises(ValueError):
            mask_membership(p,ref,mask,[.4,0.,0.],4)

    def test_marker_and_patch_are_distinct(self):
        xyz = np.array([[0.,0.,0.],[4.,0.,0.],[5.,0.,0.]])
        layout = np.zeros(3), np.zeros(3), np.ones((180,17,17)), np.zeros(3)
        result = assess(xyz,np.array([2.,1.,1.]),layout)
        self.assertEqual(result["mask_fraction"], 1.)
        self.assertEqual(result["tag_fraction"], .75)
        self.assertEqual(result["distance_p90_p99_max"], [5.,5.,5.])

    def test_periodic_crop(self):
        sample = tile(np.broadcast_to(
            (np.arange(N)+1)[None,None,:,None],(4,N,N,N)))
        np.testing.assert_array_equal(sample[1,HALF,:,HALF],(np.arange(-HALF,HALF+1)+PEAK[1])%N+1)

    def test_accelerated_translation(self):
        axes = np.array([1.,-2.,3.])
        history = []
        for t in (0.,.3,.55,1.):
            velocity = field()
            velocity[1:] = (1+t)*axes[:,None,None,None]
            history.append((np.exp(t),velocity))
        x = np.array([[0., 1., 2.],[-3.,4.,1.]])
        for h in (1,4,8):
            np.testing.assert_allclose(backtrace(x,history,h), x-1.5*axes, atol=5e-14)
        with self.assertRaises(ValueError):
            backtrace(x,history[::-1],1)
        with self.assertRaises(ValueError):
            sampler(history[0][1],np.array([[HALF+.1,0.,0.]]))

    def test_converging_flow(self):
        v = field()
        v[1:] = -.8*(np.indices(v.shape[1:])-HALF)
        x = np.array([[1.,0.,-2.],[-1.,2.,3.]])
        times = [(1.,v), (np.exp(.2),v)]
        true = x*np.exp(.16)
        error = [np.linalg.norm(backtrace(x,times,h)-true) for h in (4,8)]
        self.assertLess(error[1],.27*error[0])
        self.assertLess(error[1],1.e-4)


if __name__ == "__main__":
    unittest.main()
