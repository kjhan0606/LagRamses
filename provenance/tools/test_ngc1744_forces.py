import unittest

import numpy as np

from ngc1744_forces import PHI, UNITS_TIME_S, controls, relative, sample, summary
from ddo154_fixed_field import KPC_CM


class AngularTest(unittest.TestCase):
    def test_uniform_and_linear(self):
        # Synthetic acceleration -x,-y plus a constant translation.
        force = np.zeros((3,16,16,16))
        x,y = np.ogrid[-7.5:8:1,-7.5:8:1]
        force[0] = (3-x)[:,:,None]
        force[1] = (-4-y)[:,:,None]
        pair, centre = sample(force,np.array([2.,4.]),{"unit_length_cm":16*KPC_CM})
        unit = 16*KPC_CM/(100*UNITS_TIME_S**2)
        result = relative(pair,centre)/unit
        np.testing.assert_allclose(result[0],np.repeat([[2.],[4.]],64,axis=1))
        np.testing.assert_allclose(result[1],0,atol=1e-13)

    def test_harmonics(self):
        pair = np.stack([3+np.cos(PHI),-2*np.sin(2*PHI)])[:,None,:]
        row, = summary([1.],{"test":pair})
        self.assertAlmostEqual(row["tangent_sin2"],-2.)
        self.assertAlmostEqual(row["inward_cos1"],1.)
        self.assertAlmostEqual(row["inward_cos2"],0.)
        self.assertAlmostEqual(row["tangent_rms"],np.sqrt(2.))

    def test_spherical_control(self):
        pair = np.stack([np.cos(PHI),np.sin(PHI)])[:,None,:]*1e-10
        cases = controls(pair,np.zeros(2),np.array([2.e-10]))
        np.testing.assert_array_equal(cases["nfw"][0][1],pair[1])
        np.testing.assert_allclose(cases["nfw"][0][0]-pair[0],2.e-10,atol=0)
        np.testing.assert_array_equal(cases["local"][1],0.)
        np.testing.assert_allclose(cases["local"][0],pair*(.5+np.sqrt(.25+1.2)),atol=1e-25)
