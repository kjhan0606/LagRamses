import unittest
import numpy as np
from astropy.coordinates import SkyCoord
from mhongoose_n5068 import CENTRES, PLANES, axes, flags, footprint


class Directions(unittest.TestCase):
    def test_sky_sector(self):
        angle = np.deg2rad([224, 224+45, 224-45, 224+180])
        _,bad = flags(np.sin(angle),np.cos(angle))
        np.testing.assert_array_equal(bad, [[0,1,0,0],[0,0,1,0]])
        with self.assertRaises(ValueError):
            flags(0.,0.)

    def test_origins(self):
        ring = SkyCoord(*CENTRES["ring"])
        angle, bad = footprint(ring, ring, axes(*PLANES["outer"]))
        self.assertFalse(bad.any())
        np.testing.assert_allclose((angle[:,0,5]+180)%360-180,0.,atol=1.e-6)
        np.testing.assert_allclose(angle[:,1,5],180.,atol=1.e-6)
        _, inner = footprint(ring, ring, axes(*PLANES["inner"]))
        self.assertTrue(inner[0,:,0,5].all())
        self.assertTrue(inner[1,:,1,5].all())


if __name__=="__main__":
    unittest.main()
