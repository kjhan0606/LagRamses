import unittest
import numpy as np
from g451_capture_rows import align


class TestRows(unittest.TestCase):
    def setUp(self):
        self.left = dict(identity=np.array([1, -1, -1, 4]), ptypep=np.array([1, 2, 2, 1]),
                         x_1=np.array([.5, .99, .15, .3]), x_2=np.zeros(4), x_3=np.zeros(4),
                         mass=np.array([2., 1., 1., 3.]))
        self.right = {k: v[::-1].copy() for k, v in self.left.items()}

    def test_permutation_and_periodicity(self):
        self.right["x_1"][2] = .01
        a = align(self.left, self.right, 1)
        b = align(self.left, self.right, 2)
        self.assertEqual(a["moved"], 2)
        self.assertAlmostEqual(b["max_distance"], .02)
        self.assertAlmostEqual(b["fields"]["x_1"]["absolute"], .02)
        self.assertEqual(b["fields"]["mass"]["unequal"], 0)
        self.right["mass"][1] *= 2.
        self.assertEqual(align(self.left, self.right, 2)["fields"]["mass"]["scaled"], .5)

    def test_bad_ids_and_repeated_locations(self):
        self.right["identity"][0] = 1
        with self.assertRaises(AssertionError):
            align(self.left, self.right, 1)
        self.right["x_1"][1] = .99
        with self.assertRaises(ValueError):
            align(self.left, self.right, 2)
        self.right["identity"][1] = 2**32-1
        with self.assertRaises(AssertionError):
            align(self.left, self.right, 2)
