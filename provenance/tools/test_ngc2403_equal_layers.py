import unittest
import numpy as np
from ngc2403_equal_layers import allowed


class EqualLayers(unittest.TestCase):
    def test_normalizations(self):
        from ngc2403_equal_layers import record
        fit = dict(ml=.7,error_m_s2=1e-11)
        out = record([128,.0625],[2,16],.5,fit)
        self.assertEqual((out["qumond_ml"],out["newtonian_ml"]),(.5,.7))
        self.assertEqual(fit["ml"],.7)

    def test_boundary(self):
        # q = 0.5 has k = 3. At z = 1 and s = sqrt(13) the edge is a = 4.
        a = np.array([1.,2.,2.1,3.9,4.,5.])
        np.testing.assert_array_equal(allowed(a,.5,(2,np.sqrt(13))),[1,1,0,0,1,1])
        self.assertTrue(allowed(a,1.,(2,16)).all())
