import unittest
from unittest.mock import patch
import numpy as np
import g451_crossed_sites as sites


class Sites(unittest.TestCase):
    def setUp(self):
        self.w = np.array([.2, .3, .5])
        self.x = np.zeros((2, 2, 2, 3, 3))
        self.ok = np.ones(self.x.shape[:-1], bool)

    def test_symmetric_paths_and_interaction(self):
        self.x[:, :, 0] = np.array([[1., 3.], [5., 13.]])[:, :, None, None]
        self.x[:, :, 1] = -2.
        result = sites.contrast(self.x, self.ok, self.w)
        means = result["mean_m_s2"]
        for name, value in dict(total=12., epoch=7., location=5., interaction=6.).items():
            np.testing.assert_allclose(means[name], value)
        self.assertEqual(result["epoch_larger_all_rules"], 1.)
        for signs in result["signs"].values():
            self.assertEqual(signs["same_sign_at_both_offsets"]["in_out"], 1.)

    def test_crossed_mask_never_drops_difficult_orientations_silently(self):
        self.x[:, 1, 1] = [[1.], [2.], [3.]]
        self.x[1, 1, 1, 1, 2] = -4.
        self.ok[0, 1, 0, 2] = False
        result = sites.contrast(self.x, self.ok, self.w)
        self.assertAlmostEqual(result["common_solid_angle"], .5)
        self.assertAlmostEqual(result["location_larger_all_rules"], .2)
        np.testing.assert_allclose(result["mean_m_s2"]["total"], [-1.6, -1.6, 2.])
        self.assertEqual(result["signs"]["z29_at_z29"]["offset_sensitive"], .3)
        self.assertEqual(result["signs"]["z39_at_z29"]["unresolved"], .5)
        self.ok[1, 0, 0] = False
        self.assertIsNone(sites.contrast(self.x, self.ok, self.w)["mean_m_s2"])

    def test_shared_uniform_shift_and_common_offset(self):
        self.x[:, 1, 0] = 7.
        self.x[1, :, :] += 2.
        result = sites.contrast(self.x, self.ok, self.w)
        self.assertEqual(result["location_larger_all_rules"], 1.)
        np.testing.assert_array_equal(result["mean_m_s2"]["epoch"], 0.)
        self.x[0, 0, 1, 2, 1] = np.nan
        with self.assertRaises(ValueError):
            sites.contrast(self.x, self.ok, self.w)

    def test_exclude_luminous_pair(self):
        def fixture(stage):
            state = {m: dict(box_kpc=1000., aexp=.025, births=int(stage=="z29"),
                             active_stars=0, sinks=0) for m in sites.MODELS}
            return (state, None, None, None, None)
        with patch.object(sites, "frame", fixture), patch.object(sites, "measure") as measure:
            self.assertEqual(sites.main()["status"], "outside_starless_sample")
            measure.assert_not_called()

    def test_time_and_location_indices(self):
        from contextlib import chdir
        from tempfile import TemporaryDirectory
        from concurrent.futures import ThreadPoolExecutor

        def field(path, model, state, centres, axes):
            time, m = path
            # Independent factors for all four indices, plus the radial grid.
            return [(np.broadcast_to(100*time + 30*m + (m+1)*k + np.arange(3)[:, None, None],
                                     (3, len(axes), 3)), np.ones((3, len(axes)), bool),
                     np.ones((3, len(axes)))) for k in range(len(centres))]

        centres = np.array([[.2, .3, .4], [.4, .5, .6]])
        spins = [[1., 0., 0.], [0., 1., 0.]]
        frames = [(dict(l={}, q={}), [(t, 0), (t, 1)], centres, spins,
                   [102*t, 104*t+32]) for t in range(2)]
        (a, w), (b, z) = map(sites.normals, sites.ORDERS)
        data = np.empty((2, 2, 3, 722, 3))
        for m in range(2):
            for k in range(2):
                data[m, k] = 30*m + (m+1)*k + np.arange(3)[:, None, None]
        with TemporaryDirectory() as tmp, chdir(tmp):
            np.savez("original.npz", acceleration_m_s2=data, resolved=np.ones(data.shape[:-1], bool),
                     widest_leaf_kpc=np.ones(data.shape[:-1]), normals=np.vstack([spins, a, b]),
                     weights=np.r_[0., 0., w, z], centres=centres, radii_kpc=sites.RADII)
            with patch.object(sites, "read_field", field), patch.object(
                    sites, "ProcessPoolExecutor", lambda n, **kw: ThreadPoolExecutor(n)):
                rows = sites.measure(frames)
            self.assertEqual(len(rows), 12)
            for r in rows:
                means = r["mean_m_s2"]
                np.testing.assert_allclose(means["old_at_old"], -30.-int(r["site"] == "q"))
                np.testing.assert_allclose(means["location"], -2.)
                np.testing.assert_allclose(means["epoch"], 0.)
