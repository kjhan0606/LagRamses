import unittest
import numpy as np
from ddo133_field import volume, SIZE, UNIT_DENSITY, MSUN_G, KPC_CM


class DensityTest(unittest.TestCase):
    def test_axis_order_and_mass(self):
        stars = np.zeros((SIZE,SIZE))
        gas = stars.copy()
        stars[60,13] = 2.e7
        gas[480,502] = 1.e6
        density = volume(stars,gas,32,32)
        masses = density.sum(axis=2)*(UNIT_DENSITY*KPC_CM**3/MSUN_G)
        target = np.zeros((32,32))
        target[0,3] = 2.e7
        target[31,30] = 1.e6
        np.testing.assert_allclose(masses,target,rtol=1.e-12)
        np.testing.assert_array_equal(density,density[:,:,::-1])
        padded = volume(stars,gas,64,64)
        np.testing.assert_array_equal(padded[16:48,16:48,16:48],density)
        stars[0,0] = -1.
        with self.assertRaises(ValueError):
            volume(stars,gas,32,32)


if __name__=="__main__":
    unittest.main()
