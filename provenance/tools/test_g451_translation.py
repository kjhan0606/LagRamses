"""Synthetic checks on the geometry, flux convention and conditioning."""
from itertools import product
import unittest

import numpy as np

from g451_translation import Footprint, both, close, contribution, single


class Checks(unittest.TestCase):
    def test_shifts_and_exclusion(self):
        shape = (7,6,5)
        cells = np.array([[0,1,3],[4,3,1],[6,2,3],[1,0,1]])
        w = Footprint(cells,shape)
        data = np.random.default_rng(451).normal(size=shape)
        forbidden = data>1.
        shifted, outside = w.means(data), w.outside(forbidden)
        for xyz in product(*map(range,shape)):
            idx = tuple(((cells+xyz) % shape).T)
            self.assertAlmostEqual(shifted[xyz],data[idx].mean(),places=13)
            self.assertEqual(outside[xyz],not forbidden[idx].any())
        with self.assertRaises(AssertionError):
            Footprint(np.vstack([cells,cells[:1]]),shape)

    def test_flux(self):
        x = np.arange(10.)[:,None,None]
        f = contribution(-.02*x+3.,0)
        np.testing.assert_allclose(f[1:-1],.02,rtol=0,atol=1.e-14)
        self.assertAlmostEqual(f.sum(),0.)
        np.testing.assert_array_equal(contribution(np.ones_like(x),0),0.)

    def test_signs_and_matched_subsets(self):
        def values(arr):
            return np.array(arr).reshape(-1,1,1)
        d = values([-1.,-.98,-.96,1.,1.02,-1.1])
        v = values([.1,.11,.3,.1,0.,0.])
        x = values([.2,.5,-.1,0.,.7,-.2])
        y = values([-.2,-.5,.1,0.,.7,-.2])
        valid = values([False,True,True,True,True,True])
        self.assertEqual(both(x,y,valid),dict(count=5,first_gains_second_loses=1,
            second_gains_first_loses=1,both_gain=1,both_lose=1,first_greater=1))
        self.assertEqual(int((valid & close(d,.05,-1)).sum()),2)
        s = single(x,(d+2,d,v),valid)
        self.assertEqual(s['0.05']['density']['count'],2)
        self.assertEqual(s['0.05']['density_flux']['median'],.5)
        self.assertEqual(s['0.01']['density']['count'],0)
        self.assertAlmostEqual(s['0.05']['density']['target_percentile'],50.)
        self.assertEqual(single(x-x,(d+2,d,v),valid)['outside']['gaining'],0)


if __name__=='__main__':
    unittest.main(verbosity=2)
