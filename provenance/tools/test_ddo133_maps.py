import unittest
import numpy as np

from ddo133_maps import register, KPC, STEP, SIZE, shell_weights


class MassTest(unittest.TestCase):
    def test_centres_and_pitch(self):
        pos = STEP*np.array([[.5, 1.5], [-.5, .5]])
        grid = register(pos/KPC, np.array([2., 3.]))
        i = SIZE//2
        np.testing.assert_allclose([grid[i-1, i], grid[i, i+1], grid.sum()], [2.,3.,5.])

    def test_annuli(self):
        r, e = np.array([1.,2.,3.,4.]), np.array([0., 3., 5.])
        target = np.array([4.,5.])
        f = shell_weights(r, e, np.array([3., -1., 2., 3.]), target)
        np.testing.assert_allclose(f,[4.,0.,2.,3.])
        with self.assertRaises(ValueError):
            shell_weights(r,e,np.array([-1.,0.,2.,3.]),target)


if __name__ == "__main__":
    unittest.main()
