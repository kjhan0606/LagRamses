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

    def test_clean_window_and_projection(self):
        from ddo52_sector_recovery import projected_curvature
        clean = sectors(self.radius, self.cosine, self.inc, SYSTEMIC_KMS+self.offset,
                        np.ones(201), None, self.flux)
        los = SYSTEMIC_KMS + np.array([[32,36,32],[-32,-28,-32]])
        resolved = projected_curvature(self.radius, self.cosine, self.inc,
                                       np.ones_like(self.radius), los)
        for side in resolved:
            self.assertAlmostEqual(resolved[side], clean[side]['window_dex'])
            self.assertNotIn('masked_dex', clean[side])
        density = np.ones_like(self.radius)
        density[1,2] = 0
        missing = projected_curvature(self.radius, self.cosine, self.inc, density, los)
        self.assertIsNone(missing['negative_major_axis'])
        self.assertEqual(missing['positive_major_axis'], resolved['positive_major_axis'])

    def test_stage_accounting(self):
        from ddo52_sector_recovery import STAGES, SHIFTS, SIDES, compare
        reports = {name: {side: {k: scale*sign*i*i for i,k in enumerate(STAGES)}
                          for side,sign in SIDES.items()}
                   for name,scale in [('qumond', 0.002), ('local_vector', 0.001)]}
        result = compare(reports, 'local_vector')
        both = result['positive_minus_negative']
        for i,k in enumerate(SHIFTS):
            self.assertAlmostEqual(both[k], 0.002*(2*i+1))
        self.assertAlmostEqual(both['net_shift_dex'], 0.098)
        reports['qumond']['negative_major_axis']['window_dex'] = None
        partial = compare(reports, 'local_vector')['positive_minus_negative']
        self.assertIsNone(partial['noise_shift_dex'])
        self.assertIsNone(partial['mask_shift_dex'])
        self.assertEqual(partial['net_shift_dex'], both['net_shift_dex'])
