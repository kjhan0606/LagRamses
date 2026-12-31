"""Verify full coverage of the traced cells on either finest mesh."""
import unittest

import numpy as np

from g451_seed_check import count_fully_refined_parents


class SeedCoverage(unittest.TestCase):
    def test_finest_mask_uses_the_real_child_block_size(self):
        traced = np.array([[1, 0, 0], [2, 0, 0], [3, 0, 0]])
        for level, width in ((12, 16), (13, 32)):
            with self.subTest(level=level):
                mask = np.ones((width, width, 5*width//2))
                offset = np.array([width//2, 0, 0])
                self.assertEqual(count_fully_refined_parents(mask, offset, traced, level), 2)
                mask[-1, -1, -1] = 0
                self.assertEqual(count_fully_refined_parents(mask, offset, traced, level), 1)


if __name__ == '__main__':
    unittest.main(verbosity=2)
