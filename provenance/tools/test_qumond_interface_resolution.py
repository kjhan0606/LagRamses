"""Exercise periodic AMR face registration at both tested resolutions."""
import unittest

import numpy as np

from qumond_interface_resolution import faces
from qumond_parent_force import interface_faces, interface_residual


class InterfaceResolution(unittest.TestCase):
    def test_wrapped_slab(self):
        for coarse in (4, 5, 6):
            fine = coarse + 1
            size = 2**fine
            for axis in range(3):
                rows = []
                for level in (coarse, fine):
                    n = 2**level
                    xyz = (np.indices((n,)*3).reshape(3, -1).T + .5) / n
                    xyz = xyz[(xyz[:, axis] < .25) == (level == fine)]
                    rows.append(np.column_stack((np.zeros(len(xyz)), np.full(len(xyz), level),
                                                 xyz, np.full(len(xyz), 1/n))))
                leaves = np.vstack(rows)
                np.random.default_rng(42).shuffle(leaves)
                pairs = faces(leaves)
                c, f, normal = pairs
                self.assertEqual(len(c), 2*size**2)
                self.assertTrue(np.all(np.unique(c, return_counts=True)[1] == 4))
                distance = (leaves[f, 2:5] - leaves[c, 2:5] + .5) % 1 - .5
                np.testing.assert_allclose((distance*normal).sum(axis=1), 1.5/size)
                if coarse == 4:
                    original = interface_faces(leaves)
                    np.testing.assert_array_equal(np.column_stack(pairs), np.column_stack(original))
                reference = leaves[:, 2:5] * 4
                shifted = reference + 2
                self.assertEqual(interface_residual(pairs, shifted, reference)["jump_rms"], 0.)
                shifted[f] += 3*normal
                shifted[f, (axis+1) % 3] -= 4
                result = interface_residual(pairs, shifted, reference)
                self.assertEqual(result["normal_mean"], 3.)
                self.assertEqual(result["normal_rms"], 3.)
                self.assertEqual(result["tangent_rms"], 4.)
                self.assertEqual(result["jump_rms"], 5.)
                with self.assertRaises((ValueError, AssertionError)):
                    faces(leaves[:-1])
                with self.assertRaises((ValueError, AssertionError)):
                    faces(np.vstack((leaves, leaves[0])))


if __name__ == "__main__":
    unittest.main()
