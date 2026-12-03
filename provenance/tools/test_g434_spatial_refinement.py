"""Exercise the mass census and both directions of AMR nesting on a small snapshot."""
import hashlib
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import analyze
from lcdm_g434_spatial_refinement import REFERENCE_LOG, REFERENCE_SHA256, initial_mass_counts


class ZoomInventory(unittest.TestCase):
    def test_archived_initialization(self):
        raw = REFERENCE_LOG.read_bytes()
        self.assertEqual(hashlib.sha256(raw).hexdigest(), REFERENCE_SHA256)
        self.assertEqual(initial_mass_counts(raw.decode()),
                         {8: 16742263, 9: 121758, 10: 378814, 11: 1313387, 12: 46076200})
        with self.assertRaisesRegex(ValueError, "eight-rank particle census"):
            initial_mass_counts(raw.decode().replace("7838416 /", "7838415 /"))

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.path = Path(temporary.name) / "snapshot.h5"
        self.counts = {1: 6, 2: 15, 3: 8}
        with h5py.File(self.path, "w") as h:
            h.create_group("header").attrs["aexp"] = 0.022
            for level, centres, refined in (
                    (1, [[.5, .5, .5]], [0, 1]),
                    (2, [[.75, .25, .25], [.25, .25, .25]], [8]),
                    (3, [[.125, .125, .125]], [])):
                group = h.create_group(f"amr/level_{level}")
                for i, axis in enumerate(np.asarray(centres).T, 1):
                    group[f"xg_{i}"] = axis
                flags = np.zeros(8 * len(centres), dtype=int)
                flags[refined] = 1
                group["son_flag"] = flags
            part = h.create_group("particles")
            part["mass"] = np.repeat([64., 8., 1.], list(self.counts.values()))
            part["ptypep"] = np.zeros(29, dtype=int)
            part["levelp"] = np.full(29, 2)
            sites = [[.75, .75, .75], [.65, .15, .15], [.0625, .0625, .0625]]
            xyz = np.concatenate([np.repeat(sites, n, axis=0)
                                  for n in ([1, 2, 3], [7, 5, 3], [2, 2, 4])])
            for i, axis in enumerate(xyz.T, 1):
                part[f"x_{i}"] = axis

    def analyze(self):
        return analyze("fixture", self.path, "fixture", levels=(1, 2, 3), expected_a=.022,
                       mass_fine=1., expected_finest=8, expected_total=29,
                       count_coarse=True, expected_mass_counts=self.counts)

    def test_family_and_location_are_independent(self):
        row = self.analyze()
        self.assertEqual(row["cdm_counts_by_birth_level_and_current_spatial_level"],
                         {"1": {"1": 1, "2": 2, "3": 3}, "2": {"1": 7, "2": 5, "3": 3},
                          "3": {"1": 2, "2": 2, "3": 4}})
        self.assertEqual(row["saved_integration_level_counts"], {"1": 0, "2": 8, "3": 0})

    def test_missing_child_oct(self):
        with h5py.File(self.path, "r+") as h:
            h["amr/level_2/son_flag"][0] = 1
        with self.assertRaisesRegex(ValueError, "child octs and refined parent"):
            self.analyze()

    def test_legacy_finest_only_inventory(self):
        with h5py.File(self.path, "r+") as h:
            del h["particles/ptypep"]
        row = analyze("legacy", self.path, "fixture", levels=(1, 2, 3), expected_a=.022,
                      mass_fine=1., expected_finest=8)
        self.assertEqual(row["spatial_refinement_level_counts_from_grid_geometry"],
                         {"1": 2, "2": 2, "3": 4})

    def test_misplaced_child_with_unchanged_count(self):
        with h5py.File(self.path, "r+") as h:
            h["amr/level_2/son_flag"][8:10] = [0, 1]
        with self.assertRaisesRegex(ValueError, "child octs and refined parent"):
            self.analyze()

    def test_wrong_coarse_mass(self):
        with h5py.File(self.path, "r+") as h:
            h["particles/mass"][0] = 32.
        with self.assertRaisesRegex(ValueError, "outside the initial CDM mass families"):
            self.analyze()

    def test_coarse_family_changed_at_fixed_total(self):
        with h5py.File(self.path, "r+") as h:
            h["particles/mass"][0] = 8.
        with self.assertRaisesRegex(ValueError, "expected initial family counts"):
            self.analyze()

    def test_wrong_particle_type(self):
        with h5py.File(self.path, "r+") as h:
            h["particles/ptypep"][0] = 1
        with self.assertRaisesRegex(ValueError, "non-CDM"):
            self.analyze()


if __name__ == "__main__":
    unittest.main()
