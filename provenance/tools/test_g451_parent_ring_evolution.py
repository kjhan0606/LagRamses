"""Regression for sampling a changed field in the previous G451 frame."""
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from g451_parent_ring_evolution import previous_site_probes, compare_epochs
from g451_parent_ring_forces import RADII, site_geometry
from g451_ring_environment import SITES
from test_g451_ring_environment import gas_snapshot


class EpochTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name)/"snapshot.h5"
        gas_snapshot(self.path, dict(step=779, aexp=.025))
        with h5py.File(self.path, "r+") as h:
            for i in range(3):
                g = h[f"gravity/level_4/f_{i+1}"]
                g[:] = np.sin(np.arange(len(g))*(.13+.2*i))
        self.frames = {}
        self.prior = {"meshes": {n: {"sites": {}} for n in ("256", "512")}}
        for site, x in zip(SITES, (.97, .4), strict=True):
            centre = [x, .5, .5]
            rings = [dict(r_kpc=r, inward_m_s2=1.e-14*r) for r in RADII if r <= 8.]
            self.frames[site] = dict(xyz_box=centre, j_kpc_kms=[.5, .3, .25], rings=rings)
            for mesh in self.prior["meshes"].values():
                rows = [dict(radius_proper_kpc=r, native_qumond_m_s2=1.e-14*r) for r in RADII]
                mesh["sites"][site] = dict(centre_box=centre, rings=rows)

    def test_earlier_force_is_not_a_later_constraint(self):
        with self.assertRaises(AssertionError):
            site_geometry(self.path, 75., self.frames)
        probes = previous_site_probes(self.path, self.frames, self.prior)
        _, measured = site_geometry(self.path, 75., probes)
        for site in SITES:
            name = "old_"+site
            np.testing.assert_array_equal(probes[name]["xyz_box"], self.frames[site]["xyz_box"])
            np.testing.assert_array_equal(probes[name]["j_kpc_kms"], self.frames[site]["j_kpc_kms"])
            self.assertEqual(len(measured[name]), 6)
            self.assertEqual(self.frames[site]["rings"][0]["inward_m_s2"], 1.e-14)
        probes["old_tag"]["rings"][-1]["inward_m_s2"] += 1.e-8
        with self.assertRaises(AssertionError):
            site_geometry(self.path, 75., probes)

    def test_reject_changed_earlier_measurement(self):
        self.prior["meshes"]["512"]["sites"]["full"]["rings"][1]["native_qumond_m_s2"] *= 1.01
        with self.assertRaises(AssertionError):
            previous_site_probes(self.path, self.frames, self.prior)

    def test_reject_wrong_epoch(self):
        with h5py.File(self.path, "r+") as h:
            h["header"].attrs["nstep_coarse"] = 621
        with self.assertRaisesRegex(ValueError, "redshift 39"):
            previous_site_probes(self.path, self.frames, self.prior)

    def test_change_at_fixed_frame_and_change_of_frame(self):
        def rows(value):
            medians = {key: value for key in ("full_qumond", "interior_qumond",
                                              "exterior_qumond", "qumond_nonadditive")}
            return {s: dict(rings=[dict(radius_proper_kpc=8., inward_median_m_s2=medians,
                                        parent_resolved=True, native_amr_resolved=True)]) for s in SITES}
        fixed = {"old_"+s: [dict(radius_proper_kpc=8., full_qumond_m_s2=-3.)] for s in SITES}
        result = compare_epochs(dict(sites=rows(-1.), unsplit_sites=fixed),
                                dict(sites=rows(-2.)), self.frames, self.frames, 75.)
        for entry in result.values():
            row = entry["rings"][0]
            self.assertEqual(row["evolution_in_old_frame_m_s2"], -1.)
            self.assertEqual(row["frame_change_at_z39_m_s2"], 2.)
