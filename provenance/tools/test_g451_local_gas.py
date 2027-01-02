import unittest
import numpy as np

from g451_gas_wells import lattice, assess
from g451_local_gas import expansion, search, summarize, combine, fixed_site


def sample():
    data = np.zeros((23, 23, 23, 11))
    data[..., 10] = 1
    axis = np.arange(23)-11
    xyz = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1)
    data[..., 0] = .8 - np.sum(xyz**2, axis=-1)*.001
    trace = np.ones(data.shape[:3], bool)
    return data, trace, np.zeros(3, dtype=int), dict(omega_m=1, omega_b=1, box_kpc=4096,
                                                     velocity_unit_kms=1, H_kms_kpc=1)


class LocalGasTest(unittest.TestCase):
    def test_fixed_position(self):
        data, trace, origin, meta = sample()
        origin += [100, 200, 300]
        xyz = [111, 211, 311]
        def measure():
            return fixed_site(data, origin, trace, meta, xyz)
        self.assertEqual(measure()["rates"], [1., 1.])
        self.assertAlmostEqual(measure()["density"], search(data, trace, origin, meta)["rows"][0]["density"])
        grid = np.moveaxis(np.indices(trace.shape), 0, -1) - 11
        data[..., 1:4] = (12 - 2*grid) * data[..., :1]
        self.assertTrue(measure()["contracting_both"])
        np.testing.assert_allclose(measure()["rates"], [-1, -1])
        data[6, 11, 11, 10] = 0
        self.assertEqual(measure(), dict(xyz=xyz, covered=False))

    def test_below_then_above(self):
        args = sample()
        row, = search(*args)["rows"]
        self.assertEqual(row["xyz"], [11]*3)
        self.assertEqual(row["rates"], [1., 1.])
        self.assertLess(row["density"], 1.)
        args[0][..., 0] += .5
        self.assertEqual(search(*args)["baseline"]["strict_maxima"], 1)

    def test_mask_and_tie(self):
        args = sample()
        args[0][6, 11, 11, 10] = 0
        self.assertEqual(search(*args)["rows"], [])
        args[0][..., 10] = 1
        args[0][..., 0] = 2
        self.assertEqual(search(*args)["rows"], [])

    def test_common_coverage(self):
        data, trace, origin, meta = sample()
        first = search(data, trace, origin, meta)
        data[11, 11, 16, 10] = 0
        second = search(data, trace, origin, meta)
        result = combine(dict(l=first, q=second), origin, trace)
        self.assertEqual(result["models"]["l"]["original"]["all"]["maxima"], 1)
        self.assertEqual(result["models"]["l"]["common"]["all"]["maxima"], 0)
        self.assertIsNone(result["models"]["q"]["common"]["all"]["min_rate_r2"])

    def test_expansion_and_bulk(self):
        xyz, _, _ = lattice(4)
        data = np.ones((9, 9, 9, 4))
        for factor in (0., -.5, -2.):
            data[..., 1:] = 10 + factor*xyz
            np.testing.assert_allclose(expansion(data, 2., .25, .5), [1+factor]*2)
        data[3, 3, 3, 0] = 0
        with self.assertRaises(ValueError):
            expansion(data, 2., .25, .5)

    def test_match_well_rate(self):
        xyz, d2, _ = lattice(4)
        m = 1 + .1*xyz[..., 0]
        v = .4*xyz + .2
        z = np.zeros_like(m)
        a = assess(m, v, m, z, d2, np.zeros_like(v), 2., .4, .1)
        block = np.concatenate((m[..., None], v*m[..., None]), axis=-1)
        self.assertAlmostEqual(expansion(block, 2., .4, 1.)[0], a["core_dilation_over_H"])

    def test_distinguish_slow_expansion(self):
        rows = [dict(density=d, rates=r, gap=.03) for d,r in
                ((.99, [.1, .2]), (1., [-.5, .5]), (1.1, [-.1, -.2]))]
        counts = summarize(rows)
        self.assertEqual(counts["all"]["slower_than_hubble_both"], 3)
        self.assertEqual(counts["at_or_below_mean"]["contracting_both"], 0)
        self.assertEqual(counts["all"]["contracting_both"], 1)
