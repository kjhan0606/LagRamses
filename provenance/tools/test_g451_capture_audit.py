import unittest
import h5py
import numpy as np

from g451_capture_audit import compare, grids


class Audit(unittest.TestCase):
    def setUp(self):
        self.files = []
        for name in ("a", "b"):
            f = h5py.File(name, "w", driver="core", backing_store=False)
            self.addCleanup(f.close)
            self.files.append(f)
            f.create_group("header").attrs.update(ncpu=2, ngrid_current=0, nstep_coarse=4)
            g = f.create_group("amr/level_1")
            g.attrs["ngrid_total"] = 1
            g["ngrid_per_cpu"] = np.array([0, 1])
            g["son_flag"] = np.zeros(8, dtype=int)
            for i in "123":
                g["xg_"+i] = [.5]

    def test_count_and_multiple_differences(self):
        a, b = self.files
        b["header"].attrs["ngrid_current"] = 101
        b["amr/level_1/xg_1"][0] = .25
        b["amr/level_1/ngrid_per_cpu"][:] = [1, 0]
        result = compare(a, b)
        self.assertEqual(result["datasets"], 5)
        self.assertEqual(result["changed_attributes"], {"header/ngrid_current": ["0", "101"]})
        self.assertEqual(result["changed_datasets"]["amr/level_1/xg_1"]["scaled"], .5)
        self.assertEqual(result["changed_datasets"]["amr/level_1/ngrid_per_cpu"]["unequal"], 2)
        self.assertEqual(grids(a)["owned_per_rank"], [0, 1])

    def test_reject_nonfinite_and_wrong_grid_totals(self):
        a, b = self.files
        for f in self.files:
            f["amr/level_1/xg_2"][0] = np.nan
        with self.assertRaises(ValueError):
            compare(a, b)
        b["amr/level_1/ngrid_per_cpu"][:] = [1, 1]
        with self.assertRaises(ValueError):
            grids(b)
