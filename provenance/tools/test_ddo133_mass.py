import unittest
import numpy as np

from ddo133_mass import radial, ring_grid, KPC, DENSE, NATIVE, RADII


class ProjectionTest(unittest.TestCase):
    def test_linear_force(self):
        axis = (np.arange(40)-19.5)*.25
        x,y = np.meshgrid(axis,axis,indexing="ij")
        f = np.stack((-2*x,-4*y))
        xy = ring_grid(64)
        g = radial(f,xy,.25)
        np.testing.assert_allclose(g.mean(axis=-1),3*DENSE*KPC,atol=1.e-13)
        np.testing.assert_allclose(g[NATIVE,0],2*RADII*KPC)
        np.testing.assert_allclose(g[NATIVE,16],4*RADII*KPC)
        with self.assertRaises(ValueError):
            radial(f,2*xy,.25)

    def test_constant_acceleration(self):
        grid = np.ones((2,12,12))
        signal = radial(grid,ring_grid(256),1.)
        np.testing.assert_allclose(signal.mean(axis=-1),0.,atol=1.e-15)


if __name__=="__main__":
    unittest.main()
