import unittest
import numpy as np

from lcdm_g434_fine_modes import choose,transform,shell_totals


class FineModesTest(unittest.TestCase):
    def test_mask_only(self):
        mask = np.zeros((16,17,18))
        mask[3:11,2:10,9:17]=1
        window,n = choose(mask,np.array([1.,2.,3.]),(12,8,4))
        self.assertEqual(n,8)
        self.assertEqual([a.start for a in window],[3,2,9])
        mask[6,6,12]=0
        with self.assertRaises(ValueError):
            choose(mask,np.zeros(3),(8,))

    def test_taper_and_phase(self):
        field = np.random.default_rng(17).normal(size=(16,16,16))
        a = transform(field).ravel()
        b = transform(.5*field+3).ravel()
        ids = np.arange(len(a))%3
        for sign in (1,-1):
            old,new,pred,cross,res = shell_totals(a,sign*b,.5,ids,np.ones(len(a)),3)
            np.testing.assert_allclose(new/old,.25)
            np.testing.assert_allclose(cross/pred,sign)
            np.testing.assert_allclose(res/pred,(1-sign)**2,atol=1e-24)
