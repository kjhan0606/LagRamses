import unittest
import numpy as np
from ddo133_velocity import (grid, DENSE, OUTER, NATIVE, projected, interpolate, points,
                             squared_speeds)


class MockRotations(unittest.TestCase):
    def test_ideal(self):
        xy,t = points()
        r = np.hypot(*xy)
        signal = np.stack((DENSE**2,2.*DENSE+50.))
        v2 = interpolate(r,signal)
        expected = np.sqrt(signal[:,NATIVE[OUTER]])
        np.testing.assert_allclose(projected(t,v2),np.broadcast_to(expected,(3,2,6)),rtol=1.e-12)
        v2[0,0] = -2.
        self.assertTrue(np.isnan(projected(t,v2)[:,0]).all())

    def test_halo_assignment(self):
        ids,a = grid(4.e7,.5,"assigned")
        b = grid(4.e7*.6,.3,"held")[1]
        np.testing.assert_allclose(a[:10],b[:10],rtol=1.e-11)
        self.assertFalse(np.allclose(a[10:],b[10:]))
        self.assertEqual(ids[0][0],"qumond")
        y = squared_speeds(DENSE,DENSE*3,a)
        np.testing.assert_allclose(y[0],DENSE)
        np.testing.assert_allclose(y[1:],DENSE*3+a[1:])


if __name__=="__main__":
    unittest.main()
