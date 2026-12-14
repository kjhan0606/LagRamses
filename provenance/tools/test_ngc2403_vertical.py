import json
import unittest
import numpy as np

from ngc2403_vertical import CM_PER_KPC, sample, compare


class Vertical(unittest.TestCase):
    def test_same_sphere(self):
        n = 32
        xyz = (np.indices((3*[n]))+.5)*8/n-4
        meta = dict(unit_length_cm=8*CM_PER_KPC,unit_time_s=np.sqrt(8*CM_PER_KPC/100))
        s = np.array([1.06,1.47,2.37])
        heights = [.5,1.]
        def result(extra):
            b = -.3*xyz
            q = b-xyz
            q[2] += 3-extra*xyz[2]
            return compare(s,heights,sample(b,meta,s,heights),sample(q,meta,s,heights))
        spherical = result(0)
        json.dumps(spherical,allow_nan=False)
        np.testing.assert_allclose(spherical["midplane_excess_m_s2"],s)
        np.testing.assert_allclose(spherical["vertical_residual_m_s2"],0.,atol=1.e-14)
        self.assertLess(spherical["fits"]["full"]["min_component_error_m_s2"],1.e-14)
        flat = result(.5)
        np.testing.assert_allclose(flat["vertical_residual_m_s2"],[[.25]*3,[.5]*3])
        self.assertAlmostEqual(flat["fits"]["with_vertical"]["min_component_error_m_s2"],.5/(1+1/s[-1]))
        with self.assertRaises(ValueError):
            sample(xyz,meta,s,[1.2])
