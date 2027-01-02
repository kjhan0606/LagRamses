import unittest
import numpy as np
from g451_volume_flow import evaluate, paired, summary


def sample(rate):
    axis = np.arange(17)-8.
    xyz = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1)
    v = np.ones(xyz.shape[:3]+(11,))
    v[..., 1:4] = (rate-1)*xyz/4 + np.array([.2,-.3,.8])
    return v, np.ones(xyz.shape[:3], bool), dict(velocity_unit_kms=4., H_kms_kpc=2., box_kpc=2048.)


class FlowTest(unittest.TestCase):
    def test_signed_hubble_rates(self):
        for value in [-.25, .7, 1., 1.5]:
            mask, d, check = evaluate(*sample(value), {(8,8,8)})
            self.assertEqual(int(mask.sum()), 7**3)
            np.testing.assert_allclose(d[mask], value, rtol=0, atol=2.e-14)
            self.assertLess(check['max_abs_difference'], 2.e-14)

    def test_rotation_at_asymmetric_density(self):
        data, trace, meta = sample(1)
        x, y, z = np.indices(trace.shape)-8
        data[..., 0] = 1 + .01*(x + 2*y - 3*z)
        data[..., 1] -= y
        data[..., 2] += x
        data[..., 1:4] *= data[..., 0, None]
        mask, d, _ = evaluate(data, trace, meta, {(6,8,9)})
        np.testing.assert_allclose(d[mask], 1., rtol=0, atol=2.e-13)

    def test_off_centre_infall(self):
        data, trace, meta = sample(-.1)
        data[9,8,8,0] = 1.e4
        data[..., 1:4] *= data[..., 0, None]
        trace[:] = False
        trace[8,8,8] = True
        mask, d, _ = evaluate(data, trace, meta, {(8,8,8)})
        self.assertTrue((d[mask, :2] > 0).all())
        np.testing.assert_allclose(d[mask, 2:], -.1, atol=2.e-12)

    def test_missing_coverage(self):
        data, trace, meta = sample(.6)
        data[3,8,8,10] = 0
        with self.assertRaises(ValueError):
            evaluate(data, trace, meta, {(8,8,8)})
        mask, d, _ = evaluate(data, trace, meta, {(9,8,8)})
        self.assertTrue(np.isnan(d[~mask]).all())
        self.assertEqual(int(mask.sum()), 3*7*7)

    def test_empty_samples(self):
        one = np.array([[-.1, .2], [.4, .9], [-1., -1.], [1., 1.1]])
        empty = summary(one[:0])
        self.assertEqual(empty["centres"], 0)
        self.assertIsNone(empty["minimum"])
        rates = paired(one, np.ones_like(one)*1.2)
        self.assertEqual(rates["l_slower_q_faster_both"], 3)
        self.assertEqual(rates["l"]["contracting_both"], 1)
        self.assertEqual(rates["l"]["contracting"], [2, 1])
        with self.assertRaises(ValueError):
            paired(one, one[:1])
        with self.assertRaises(ValueError):
            summary(np.array([[0., np.nan]]))
