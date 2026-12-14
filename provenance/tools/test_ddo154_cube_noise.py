import unittest

import numpy as np

from ddo154_cube_noise import summarize


class Noise(unittest.TestCase):
    def test_shared_noise_and_channel_pedestal(self):
        a = np.random.default_rng(3).normal(size=(10,16,16))
        b = -2*a+np.arange(10)[:,None,None]
        s = summarize([a,b])
        np.testing.assert_allclose(s["cross_by_channel"],-1.)
        np.testing.assert_allclose(s["rms"][1],np.array(s["rms"][0])*2)
        np.testing.assert_allclose(np.array(s["means"][1])+2*np.array(s["means"][0]),
                                   np.arange(10),atol=1e-14)

    def test_direction_and_no_wrap(self):
        a = np.random.default_rng(8).normal(size=(8,24,24))
        for axis,name in enumerate(("channel","row","column")):
            b = np.roll(a,1,axis=axis)
            if axis:
                a[:]=a-a.mean(axis=(1,2),keepdims=True)
            m = summarize([a,b])["correlations"][name]["1"]
            self.assertAlmostEqual(m[0][1],1.)
            self.assertLess(abs(m[1][0]),.12)

    def test_invalid(self):
        for a in (np.zeros((2,8,12,12)),np.full((2,8,12,12),np.nan),np.ones((2,4,12,12))):
            with self.assertRaises(ValueError):
                summarize(a)
