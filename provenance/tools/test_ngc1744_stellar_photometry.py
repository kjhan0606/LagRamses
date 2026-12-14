"""Synthetic tests of centre sensitivity without real maps or velocities."""
import unittest
import numpy as np

from ngc1744_stellar_photometry import centre_support


class CentreTest(unittest.TestCase):
    def setUp(self):
        y,x = np.indices((101,101))
        self.image = .1+np.exp(-((x-50.5)**2+(y-50.5)**2)/400)
        self.mask = np.zeros_like(x)

    def run_grid(self):
        return centre_support(self.image,self.mask,{'P3':(50.5,50.5),'HI':(54.5,50.5)},
                              np.diag([-1.,1.]),.1,.01,[0,16,32])

    def test_offset(self):
        rows = self.run_grid()
        for centred,shifted in zip(rows[::2],rows[1::2]):
            self.assertAlmostEqual(centred['asymmetry_nominal'],0)
            self.assertGreater(shifted['asymmetry_nominal'],.01)
            self.assertGreater(shifted['asymmetry_higher_sky'],shifted['asymmetry_lower_sky'])

    def test_shared_mask(self):
        self.mask[56:63,51:56] = 1
        self.image[43,52] = np.nan
        rows = self.run_grid()
        self.assertLess(rows[0]['common_fraction'],1)
        for first,second in zip(rows[::2],rows[1::2]):
            self.assertEqual(first['common_pairs'],second['common_pairs'])
            self.assertAlmostEqual(first['asymmetry_nominal'],0)

    def test_nonpositive(self):
        self.image.fill(.05)
        self.assertIsNone(self.run_grid()[0]['asymmetry_nominal'])
        self.mask.fill(1)
        with self.assertRaises(ValueError):
            self.run_grid()
