"""Small global-oct fixtures for the native G451 checkpoint measurement."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py
import numpy as np

from zoom_epoch import measure


class Coverage(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / "data_00002.h5"
        self.path.with_name("COMPLETE").write_text("00002\n")
        self.path.with_name("info_00002.txt").write_text("aexp = 0.02\nunit_d = 1.66e-24\n")

    def build(self, *, levelmin=1, last=20, special=3):
        """Refine one path to L20, with extra branches ending at L19."""
        with h5py.File(self.path, "w") as f:
            f.create_group("header").attrs.update(dict(
                ndim=3, ncoarse=1, nboundary=0, levelmin=levelmin,
                nlevelmax=20, nstep_coarse=160, aexp=.02, qumond_source_generation=160,
                qumond_source_mode=127, qumond_force_enabled=1,
                qumond_particle_cloud_width=2.**-19, qumond_sink_cloud_width=2.**-19))
            particles = f.create_group("particles")
            particles.attrs.update(dict(npart_total=0, nstar_tot=0))
            for name in ("ptypep", "identity", "birth_epoch", "mass", "mp0"):
                particles.create_dataset(name, shape=(0,))
            f.create_group("sinks").attrs["nsink"] = 0
            octs = 8**(levelmin-1)
            for level in range(levelmin, last+1):
                mesh = f.create_group(f"amr/level_{level}")
                gas = f.create_group(f"hydro/level_{level}")
                mesh.attrs["ngrid_total"] = octs
                flags = np.zeros(8*octs, dtype="i4")
                octs = 0 if level == last else special if level == 18 else 1
                flags[:octs] = 1
                mesh["son_flag"] = flags
                for i, value in [(1, 1.), (2, 0.), (3, 0.), (4, 0.), (5, 2.),
                                 (7, .75), (18, .625), (19, .875)]:
                    gas[f"uold_{i}"] = np.full(len(flags), value)

    def test_complete_l20_rounds_below_unity_in_double(self):
        # The first 17 levels sum exactly. The next three levels have
        # 5, 23 and 8 leaves. The old test failed on this complete box.
        volume = 1. - 2.**-51
        for n, level in [(5, 18), (23, 19), (8, 20)]:
            volume += n / 8**level
        self.assertEqual(volume, 1.-2.**-53)
        self.build()
        for model, tracer in [("l", .625), ("q", .875)]:
            summary = measure(self.path, model, 20, target=.02)
            self.assertEqual(summary["leaves"], 17*7 + 5 + 23 + 8)
            self.assertEqual(summary["tagged_leaves"], summary["leaves"])
            self.assertAlmostEqual(summary["tagged_mass_box"], tracer)
            self.assertAlmostEqual(summary["gas_mass_box"], 1.)
            self.assertEqual(summary["peak_tagged_hydrogen_cm3"], .75)
            self.assertEqual(summary["checkpoint_bytes"], self.path.stat().st_size)

    def test_capture_requires_explicit_matching_mode(self):
        self.build()
        kwargs = dict(target=.02, qumond_step=None, capture=True)
        with self.assertRaisesRegex(ValueError, "source mode"):
            measure(self.path, "q", 20, **kwargs)
        with h5py.File(self.path, "r+") as f:
            f["header"].attrs.modify("qumond_source_mode", 255)
        with self.assertRaisesRegex(ValueError, "source mode"):
            measure(self.path, "q", 20, target=.02)
        with self.assertRaisesRegex(ValueError, "fixed-epoch"):
            measure(self.path, "l", 20, **kwargs)
        self.assertAlmostEqual(measure(self.path, "q", 20, **kwargs)["gas_mass_box"], 1.)

    def test_missing_one_finest_leaf(self):
        self.build(special=1)
        # Counting seven L20 leaves instead of eight was invisible in float64.
        volume = 1. - 2.**-51
        for level in (18, 19, 20):
            volume += 7 / 8**level
        self.assertEqual(volume, 1.)
        with h5py.File(self.path, "r+") as f:
            f["amr/level_20/son_flag"][2] = 1
        with self.assertRaisesRegex(ValueError, "Incomplete leaf coverage"):
            measure(self.path, "l", 20)

    def test_inactive_levels_and_declared_minimum(self):
        self.build(levelmin=2, last=3)
        summary = measure(self.path, "q", 20)
        self.assertEqual(summary["leaves"], 63+8)
        self.assertEqual(summary["gas_mass_box"], 1.)

    def test_nonbinary_refinement_flag(self):
        self.build(last=2)
        with h5py.File(self.path, "r+") as f:
            f["amr/level_1/son_flag"][0] = 2
        with self.assertRaisesRegex(ValueError, "Invalid refinement flag"):
            measure(self.path, "q", 20)

    def test_disconnected_finer_level(self):
        self.build(last=2)
        with h5py.File(self.path, "r+") as f:
            f["amr/level_1/son_flag"][0] = 0
        with self.assertRaisesRegex(ValueError, "active oct count"):
            measure(self.path, "l", 20)

    def test_misaligned_native_arrays(self):
        for key in ("hydro/level_2/uold_7", "amr/level_2/son_flag"):
            with self.subTest(key=key):
                self.build(last=2)
                with h5py.File(self.path, "r+") as f:
                    del f[key]
                    f[key] = np.zeros(9, dtype="i4")
                with self.assertRaisesRegex(ValueError, "Misaligned"):
                    measure(self.path, "l", 20)


if __name__ == "__main__":
    unittest.main()
