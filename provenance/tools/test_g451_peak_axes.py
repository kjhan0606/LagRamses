"""Synthetic tests for separation of epoch, centre and angular momentum axis."""

from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from g451_peak_axes import EPOCHS, RADII, both_epochs, compare, contrast, sample, split
from ramses_snapshot_units import M_PER_KPC, SnapshotUnits
from rar_zoom_ring_forces import measure
from test_g451_ring_environment import gas_snapshot


class GeometryTest(unittest.TestCase):
    def test_nonadditive_change(self):
        r = split(10., 7., 14., 17.)
        self.assertEqual((r["centre"], r["axis"], r["interaction"]), (7., 0., 6.))
        self.assertEqual(r["axis_at_old_centre"], -3.)
        self.assertEqual(r["axis_at_new_centre"], 3.)

    def test_reversing_both_labels_reverses_the_effect(self):
        a, b = split(2., 5., 7., 16.), split(16., 7., 5., 2.)
        for key in ("centre", "axis"):
            self.assertEqual(a[key], -b[key])

    def test_epoch_is_not_geometry(self):
        def block(origin):
            return {c: {j: origin+20*i-3*k for k, j in enumerate(EPOCHS)} for i, c in enumerate(EPOCHS)}
        r = contrast(block(0.), block(-2.), float)
        self.assertEqual(r["fixed_earlier"], -2.)
        self.assertEqual(r["fixed_later"], -2.)
        self.assertEqual(r["reselected"], 15.)
        self.assertEqual(r["at_later"]["centre"], 20.)
        self.assertEqual(r["at_later"]["axis"], -3.)

    def test_plane_and_sphere_for_linear_force(self):
        centre = np.array([.99, .4, .5])
        def field(handle, points, *levels):
            x = ((points-centre+.5) % 1-.5)*100.
            values = np.array([20., -14., 12.])-x*np.array([1., 2., 5.])
            return np.full(len(x), 9), np.arange(len(x)), values

        with tempfile.TemporaryDirectory() as tmp, h5py.File(Path(tmp)/"synthetic.h5", "w") as h:
            h.create_group("header").attrs.update(levelmin=9, nlevelmax=9)
            units = SnapshotUnits(100., (100.*M_PER_KPC)**.5, None, "test")
            with patch("g451_peak_axes.leaf_forces", field):
                rings = sample(h, units, centre, [[0., 0., 1.], [1., 0., 0.]])
        for radius, r in zip(RADII, rings, strict=True):
            self.assertTrue(r["resolved"])
            np.testing.assert_allclose([r["mean_288"], r["mean_1152"]], radius*8./3.)
            for label, v in zip(EPOCHS, (1.5, 3.5), strict=True):
                np.testing.assert_allclose([r[label]["median_256"], *r[label]["medians_64"]], v*radius)

    def test_parallel_epoch_results_match_their_own_references(self):
        with tempfile.TemporaryDirectory() as tmp:
            names, states, frames = [], [], {}
            for i, t in enumerate(EPOCHS):
                p = Path(tmp)/(t+".h5")
                state = dict(step=621+i, aexp=.02+.005*i, box_kpc=60.+15*i,
                             active_stars=0, births=0)
                gas_snapshot(p, state)
                with h5py.File(p, "r+") as h:
                    for k in range(3):
                        g = h[f"gravity/level_4/f_{k+1}"]
                        g[:] = np.cos(np.arange(len(g))*(.13+.02*i+k))
                centre = [.99-.45*i, .3, .4]
                spin = [.4, .2, .9-i]
                r = measure(p, RADII, [0.], centre, spin, 64)["rings"]
                ref = [dict(r_kpc=x["radius_physical_kpc"], inward_m_s2=x["inward_force_median_m_s2"])
                       for x in r]
                frame = dict(xyz_box=centre, j_kpc_kms=spin, rings=ref)
                frames[t] = dict(profiles={"one": frame}, selections=dict(tag="one", full="one"))
                names.append(p)
                states.append(state)
            data = both_epochs("q", *names, *states, frames)
            self.assertEqual(compare(data)["full"], compare(data)["tag"])
            self.assertNotEqual(data["earlier"], data["later"])

    def test_leaf_sampling_and_reversed_axis(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"snapshot.h5"
            gas_snapshot(path, dict(step=779, aexp=.025))
            centre = np.array([.97, .4, .47])
            j = np.array([.5, .3, .25])
            with h5py.File(path, "r+") as h:
                for i in range(3):
                    g = h[f"gravity/level_4/f_{i+1}"]
                    g[:] = np.cos(np.arange(len(g))*(.11+.2*i))
                from ramses_snapshot_units import physical_units
                data = sample(h, physical_units(path, .025, 2.1, 70.), centre, [j, -j])
            existing = measure(path, RADII, [0.], centre, j, 64)["rings"]
            for r, row in zip(data, existing, strict=True):
                np.testing.assert_allclose(r["earlier"]["medians_64"][0],
                                           row["inward_force_median_m_s2"], rtol=1.e-10, atol=1.e-26)
                np.testing.assert_allclose(r["earlier"]["median_256"], r["later"]["median_256"],
                                           rtol=1.e-10, atol=1.e-26)
            self.assertFalse(data[0]["resolved"])
            self.assertTrue(data[-1]["resolved"])
