import unittest

import numpy as np

from ngc1744_streaming import density_gradient, Streaming, KPC_PER_ARCSEC


class StreamingTest(unittest.TestCase):
    def test_surface_gradient(self):
        edges = np.arange(0.,161.,16.)
        radii = (edges[1:]+edges[:-1])*KPC_PER_ARCSEC/2
        for coefficient in [-.02,.02]:
            mass = np.diff(edges**2)*np.exp(coefficient*radii**2)
            slope = density_gradient(edges,mass)
            np.testing.assert_allclose(slope(radii),2*coefficient*radii**2,atol=1e-12)
            self.assertEqual(slope(np.array([0.]))[0],0.)
            mass[5] = 0.
            self.assertTrue(np.isnan(density_gradient(edges,mass)(radii[6])))

    def test_pressure_and_failure(self):
        flow = Streaming(8.,0.,lambda r: np.array([-1.,1.,-2.]))
        speed = flow.project(np.ones(3),np.full(3,100.),np.ones(3),np.zeros(3))
        np.testing.assert_allclose(speed[:2]/np.sin(np.deg2rad(62)),[6.,np.sqrt(164.)])
        self.assertTrue(np.isnan(speed[2]))

    def test_flow_axis_and_sign(self):
        radii = np.array([16.,32.,64.,64.])*KPC_PER_ARCSEC
        for v in (-5.,5.):
            speed = Streaming(0.,v,None).project(radii,np.ones(4),np.array([0.,0.,0.,1.]),
                                                  np.array([1.,1.,-1.,0.]))
            np.testing.assert_allclose(speed/np.sin(np.deg2rad(62)),[v/2,v,-v,1.])
