"""Exercise paired force readback on two synthetic RAMSES meshes."""

import copy
from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "provenance/tools"))
from rar_zoom_force_convergence import measure_change
from rar_zoom_ring_forces import measure, radial_support
from ramses_snapshot_units import M_PER_KPC


def write_snapshot(path, level, strength):
    """Create a periodic, uniform box with an inward harmonic force near the centre."""
    side = 2**level
    children = (np.arange(8)[:, None] >> np.arange(3)) & 1
    oct_centres = (np.indices((side // 2,) * 3).reshape(3, -1).T + .5) / (side // 2)
    xyz = oct_centres[:, None, :] + (children - .5) / side
    force = strength * (.5 - xyz)
    with h5py.File(path, "w") as handle:
        header = handle.create_group("header")
        header.attrs.update(aexp=1., boxlen=1., boxlen_ini=.008, h0=100., nboundary=0,
                            levelmin=level, nlevelmax=level)
        amr = handle.create_group(f"amr/level_{level}")
        gravity = handle.create_group(f"gravity/level_{level}")
        amr["son_flag"] = np.zeros(side**3, dtype=int)
        for axis in range(3):
            amr[f"xg_{axis+1}"] = oct_centres[:, axis]
            gravity[f"f_{axis+1}"] = force[:, :, axis].ravel()


class ZoomForceConvergenceTest(unittest.TestCase):
    def test_shared_leaves_without_centre_overlap(self):
        with tempfile.TemporaryDirectory() as directory:
            reports = []
            for level in (3, 5):
                path = Path(directory) / f"{level}.h5"
                write_snapshot(path, level, strength=1.)
                reports.append(measure(path, [2.625, 2.125, 2.375], [0.], [.5]*3, [0,0,1], 4))
        bend = measure_change(*reports)["curvature"][0]
        self.assertTrue(bend["all_max_widths_decreased"])
        self.assertFalse(bend["touches_center_leaf"])
        coarse, fine = [bend["radial_support"][k] for k in ("coarse", "fine")]
        self.assertEqual(coarse["azimuths_with_three_distinct_leaves"], 0)
        self.assertEqual(coarse["middle_azimuths_reusing_flank_leaf"], 4)
        self.assertEqual(coarse["shared_leaves_left_right"], 4)
        self.assertEqual(fine["azimuths_with_three_distinct_leaves"], 4)
        self.assertTrue(fine["disjoint_rings"])
        broken = dict(reports[0], radial_support=[])
        with self.assertRaisesRegex(ValueError, "support"):
            measure_change(broken, reports[1])

    def test_cross_angle_sharing_and_level_identity(self):
        cells = np.array([[[[4,1], [4,2], [4,3], [4,4]],
                           [[4,2], [4,1], [4,6], [4,7]],
                           [[5,2], [5,1], [5,6], [5,7]]]])
        row, = radial_support(cells, np.array([1,2,3]), [0])
        self.assertEqual(row["azimuths_with_three_distinct_leaves"], 4)
        self.assertEqual(row["shared_leaves_left_middle"], 2)
        self.assertEqual(row["middle_azimuths_reusing_flank_leaf"], 2)
        self.assertEqual(row["shared_leaves_middle_right"], 0)
        self.assertFalse(row["disjoint_rings"])

    def test_matched_ring_readback_and_mismatched_frames(self):
        with tempfile.TemporaryDirectory() as directory:
            coarse_path, fine_path = (Path(directory) / name for name in ("coarse.h5", "fine.h5"))
            write_snapshot(coarse_path, 3, strength=1.)
            write_snapshot(fine_path, 4, strength=1.)
            args = dict(radii=[2.25], heights=[0., .25], center=[.5]*3, normal=[0, 0, 1], azimuths=4)
            coarse, fine = (measure(path, **args) for path in (coarse_path, fine_path))
            readback = measure_change(coarse, fine)
        for row in readback["rings"]:
            self.assertEqual(row["maximum_leaf_width_kpc_coarser_finer"], [1., .5])
            self.assertEqual(row["maximum_leaf_width_ratio_finer_to_coarser"], .5)
            self.assertEqual(row["distinct_leaf_cells_coarser_finer"], [4, 4])
            self.assertEqual(row["azimuths_in_center_leaf_coarser_finer"], [0, 0])
            # Containing-leaf sampling at 2.25 kpc returns different values
            # on the two meshes even for identical continuous harmonic forces.
            acceleration_unit = 8 * M_PER_KPC / (M_PER_KPC / 100)**2
            expected = np.array([.3125, .28125]) * acceleration_unit
            np.testing.assert_allclose(row["inward_force_median_m_s2_coarser_finer"], expected, rtol=1e-13)
            self.assertAlmostEqual(row["inward_force_change_m_s2"], expected[1] - expected[0], delta=1e-25)
            speeds = np.sqrt(expected * 2.25 * M_PER_KPC) / 1000
            self.assertAlmostEqual(row["force_equivalent_speed_change_km_s"], speeds[1] - speeds[0])

        for key, value in (("center_box", [.51, .5, .5]), ("disc_normal", [0, 1, 0]),
                           ("scale_factor", .9), ("azimuths_per_ring", 8)):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "differ"):
                measure_change(coarse, dict(fine, **{key: value}))
        with self.assertRaisesRegex(ValueError, "distinct snapshots"):
            measure_change(coarse, coarse)
        with self.assertRaisesRegex(ValueError, "unique ring locations"):
            measure_change(coarse, dict(fine, rings=[fine["rings"][0]] * 2))
        with self.assertRaisesRegex(ValueError, "radii or heights"):
            measure_change(coarse, dict(fine, rings=fine["rings"][:1]))

        no_support = copy.deepcopy(fine)
        no_support["rings"][0]["inward_force_median_m_s2"] = 0.
        no_support["rings"][0]["force_equivalent_speed_km_s"] = None
        row = measure_change(coarse, no_support)["rings"][0]
        self.assertLess(row["inward_force_change_m_s2"], 0.)
        self.assertIsNone(row["absolute_force_change_over_fine_force_magnitude"])
        self.assertIsNone(row["force_equivalent_speed_change_km_s"])


if __name__ == "__main__":
    unittest.main()
