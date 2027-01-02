import unittest
import numpy as np

from g451_site_strain import strain


class Gradient(unittest.TestCase):
    def test_affine(self):
        x = np.moveaxis(np.indices((9,9,9)),0,-1)-4
        gas = np.ones((9,9,9,4))
        gas[...,0] = 7 + x[...,0]
        for peculiar, expected in [(np.zeros((3,3)),[1,1,1]),
                (np.array([[-4,3,0],[-3,-2,0],[0,0,1]]),[-3,-1,2])]:
            gas[...,1:4] = gas[...,:1]*(x@peculiar*2*3+10)/5
            for r in (2,4):
                fit = strain(gas,2,3,5,r)
                np.testing.assert_allclose(fit["rates_over_H"],expected,atol=1.e-12)
                self.assertLess(fit["residual_rms_kms"],1.e-11)

    def test_missing(self):
        with self.assertRaises(ValueError):
            strain(np.zeros((9,9,9,4)),1,1,1,2)
