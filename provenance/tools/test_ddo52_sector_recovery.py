"""Synthetic signed moment tests for DDO 52."""
import unittest

import numpy as np

from ddo52_sector_recovery import PRIMARY, SYSTEMIC_KMS, sectors, stacked_speed


class SectorRecovery(unittest.TestCase):
    def setUp(self):
        self.radius = np.tile(np.asarray(PRIMARY), (2,1))
        self.cosine = np.array([[1.]*3,[-1.]*3])
        self.inc = np.arcsin(.8)
        self.offset = np.arange(-100.,101.)
        self.flux = np.zeros((201,2,3))
        for i,channel in enumerate([[32,36,32],[-32,-28,-32]]):
            for j,offset in enumerate(channel):
                self.flux[100+offset-1:100+offset+2,i,j] = [1.,2.,1.]
        self.mask = np.ones_like(self.flux)
        self.flux[0] = 1000  # out of the common window

    def measure(self, step=1):
        return sectors(self.radius,self.cosine,self.inc,SYSTEMIC_KMS+self.offset[::step],
                       np.ones(201),self.mask[::step],self.flux[::step])

    def test_opposite_signs(self):
        result = self.measure()
        self.assertEqual(result,self.measure(-1))
        for side, centre in [('positive_major_axis',45),('negative_major_axis',35)]:
            self.assertAlmostEqual(result[side]['masked_dex'],2*np.log10(centre/40))

    def test_asymmetric_selection(self):
        self.mask[137,0,1] = 0
        result = self.measure()
        positive = result['positive_major_axis']
        self.assertLess(positive['masked_dex'],positive['window_dex'])
        negative = result['negative_major_axis']
        self.assertEqual(negative['window_dex'],negative['masked_dex'])
        self.mask[:,0,1] = 0
        result = self.measure()
        self.assertIsNone(result['positive_major_axis']['masked_dex'])
        self.assertEqual(negative,result['negative_major_axis'])

    def test_signed_flux(self):
        row = stacked_speed(np.array([10.,20.]),np.array([2.,1.]),
                            np.array([[-.5],[3.]]),np.array([.5]),np.ones((2,1)))
        self.assertAlmostEqual(row['speed_kms'],50)
