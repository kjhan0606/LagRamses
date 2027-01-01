import unittest
import numpy as np
from g451_parent_coverage import coverage, mask_counts, zoom_cells


class ParentCoverage(unittest.TestCase):
    def test_boundary_and_axis_order(self):
        mask = np.ones((2, 4, 5))
        mask[0, 0, 1] = -1
        cells = np.array([[0,0,0],[1,0,0],[2,1,0],[3,0,0],[4,0,0]])
        np.testing.assert_array_equal(mask_counts(mask, np.array([1,0,0]), cells, 2), [4,7,8,0,0])

    def test_mask_does_not_imply_trace(self):
        data = coverage(np.array([11,12,13]), np.array([4.,2.,3.]), [12],
                        np.array([4,8,8]), 2, 3.5, [1.,3.,4.])
        self.assertEqual(data["first_outside_trace"]["id"], 13)
        self.assertEqual(data["first_incomplete"]["id"], 11)
        self.assertIsNone(data["first_empty"])
        self.assertEqual(data["at_r200c"]["outside_trace"], 1)
        self.assertEqual(data["at_r200c"]["incomplete"], 0)
        self.assertIsNone(data["rings"][0]["marked_volume_fraction"])
        self.assertAlmostEqual(data["rings"][-1]["marked_volume_fraction"], 20/24)

    def test_missing_trace(self):
        with self.assertRaises(ValueError):
            coverage(np.array([4]),np.array([1.]),[4],np.array([7]),2,2.,[1.])

    def test_shift_and_ids(self):
        mapping = np.array([[255,0,2],[0,255,4]], dtype=np.uint8)
        shift = np.array([1,-1,2])
        np.testing.assert_array_equal(zoom_cells(np.array([2,1]),mapping,shift), [[1,254,6],[0,255,4]])
        for ids in ([0,1],[1,3],[1,1]):
            with self.assertRaises(ValueError):
                zoom_cells(np.array(ids),mapping,shift)


if __name__ == "__main__":
    unittest.main()
