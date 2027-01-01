from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py
import numpy as np

from rar_zoom_ring_forces import take_cells
from g451_plane_scan import read_field, normals, radial, combine, classify, ring_directions


class PlaneTests(unittest.TestCase):
    def test_batched_cells_preserve_order_and_repeated_rays(self):
        # Cross two slab boundaries and touch only two rows in the last slab.
        unique = np.r_[0:65536:101, 65535, 65536:131072:107, 131072, 131082]
        rows = np.r_[unique[::-1], unique[::4], 0, 65536, 131082]
        with TemporaryDirectory() as tmp, h5py.File(Path(tmp) / "cells.h5", "w") as f:
            for dtype in (np.int32, np.float64):
                data = np.arange(131083, dtype=dtype) - 70001
                d = f.create_dataset(dtype.__name__, data=data, chunks=(512,))
                for query in (rows, rows[:512], rows[:0]):
                    result = take_cells(d, query)
                    self.assertEqual(result.dtype, data.dtype)
                    np.testing.assert_array_equal(result, data[query])
                with self.assertRaises(IndexError):
                    take_cells(d, np.r_[rows, len(data)])

    def test_manifest_path_with_real_leaf_reader(self):
        with TemporaryDirectory() as temporary:
            path = Path(temporary) / "data_00004.h5"
            with h5py.File(path, "w") as f:
                f.create_group("header").attrs.update(
                    aexp=.02, boxlen_ini=25., h0=50., boxlen=1, nstep_coarse=621,
                    nboundary=0, qumond_force_enabled=1, qumond_source_generation=621,
                    levelmin=1, nlevelmax=1)
                f.create_group("sinks").attrs["nsink"] = 0
                f["particles/mass"] = np.empty(0)
                f["amr/level_1/son_flag"] = np.zeros(8, int)
                for i in (1, 2, 3):
                    f[f"amr/level_1/xg_{i}"] = [.5]
                    f[f"gravity/level_1/f_{i}"] = np.full(8, float(i))
            # str is the type obtained by splitting the paired snapshot list.
            state = dict(step=621, aexp=.02, box_kpc=1000., active_stars=0, births=0)
            (value, ok, widths), = read_field(str(path), "q", state, [[.5]*3], [[0., 0., 1.]])
            np.testing.assert_array_equal(value, np.zeros((3, 1, 3)))
            np.testing.assert_array_equal(widths, np.full((3, 1), 500.))
            self.assertFalse(ok.any())

    def test_hemisphere(self):
        for n in (12, 24):
            axes, w = normals(n)
            self.assertEqual(len(w), n*n)
            self.assertAlmostEqual(w.sum(), 1.)
            np.testing.assert_allclose((axes.T*w) @ axes, np.eye(3)/3, atol=1.e-14)
        with self.assertRaises(ValueError):
            normals(5)

    def test_central_subtraction_and_quadrupole(self):
        axes, _ = normals(4)
        rays = np.array([ring_directions(axis, 128)[1] for axis in axes])
        centre = np.array([5., -2., 7.])
        for tensor in (np.eye(3), -np.eye(3), np.array([[1., 2., 0.], [2., 3., 1.], [0., 1., -4.]])):
            result = radial(centre, centre - rays @ tensor, rays)
            expected = .5*(np.trace(tensor) - np.sum((axes @ tensor)*axes, axis=1))
            np.testing.assert_allclose(result, np.repeat(expected[:, None], 3, axis=1), atol=2.e-14)

    def test_fixed_field_or_peak(self):
        cases = np.array([[1., -1.], [1., 1.]])[:, :, None, None]*np.ones((2, 2, 4, 3))
        result = combine(cases, np.ones((2, 2, 4), bool), np.ones(4)/4)
        for name, pair in zip(("fields_at_peak_l", "fields_at_peak_q", "peaks_in_field_l", "peaks_in_field_q"),
                              ("in_in", "out_in", "in_out", "in_in")):
            self.assertEqual(result[name]["all_resolved"][pair], 1.)

    def test_resolution_and_angular_instability(self):
        values = np.ones((2, 4, 3))
        values[0, 1, 1] = -1.
        values[1, 2, :] = 0.
        ok = np.ones((2, 4), bool)
        ok[1, 3] = False
        result = classify(values, ok, np.array([.1, .2, .3, .4]))
        self.assertEqual(result["unresolved"], .4)
        self.assertEqual(result["offset_sensitive"], .2)
        self.assertEqual(result["all_resolved"]["zero"], .3)
        self.assertEqual(result["same_sign_at_both_offsets"]["in_in"], .1)
        values[0, 0, 0] = np.nan
        with self.assertRaises(ValueError):
            classify(values, ok, np.ones(4)/4)
