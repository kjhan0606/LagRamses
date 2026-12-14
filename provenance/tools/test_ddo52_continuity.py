import unittest
import numpy as np
from ddo52_continuity import modes, constrained_minimum, polar_gas
from ddo52_octant_beam import measure


class Continuity(unittest.TestCase):
    def test_flux_and_rotating_pattern(self):
        r = np.linspace(1,5,81)
        phi = np.arange(64)*np.pi/32
        gas = (1+.15*np.sin(3*phi))*r[:,None]
        vc = 20+2*np.cos(3*phi)+0*r[:,None]
        u,v,c = modes(r,phi,gas,vc,[1.,3.,5.])
        np.testing.assert_allclose(c,-.15j,atol=1.e-14)
        x = np.arange(1.,9.)
        derivative = np.gradient(r**2*(u@x),r,edge_order=2)
        np.testing.assert_allclose(derivative+3j*r*(v@x+2+(20-r*x[1])*c),0.,atol=2e-12)

    def test_minimum(self):
        speed = np.column_stack([[1.,2.,0.],np.eye(3)])
        bend = np.array([0.,1.,1.,0.])
        x = constrained_minimum(speed,bend,1.)
        np.testing.assert_allclose(x,[1.,1.,0.,0.],atol=1e-14)
        with self.assertRaises(ValueError):
            constrained_minimum(speed,0*bend,1.)

    def test_map_beam(self):
        y,x = (np.indices((256,256))-127.5)*.125
        gas = 1+.17*np.sin(3*np.arctan2(y,x))
        self.assertGreater(polar_gas(gas,np.array([2.]),np.array([np.pi/6]))[0,0],1.16)
        a = np.arange(1,53)*4.5
        g = np.full((52,64),1e-11)
        q = 2*g*(1+.08*np.cos(3*np.arange(64)*np.pi/32))
        result = measure(a,a*.05,g,q,g[:,0],dict(inclination_deg=55.1,pa_deg=6.5),
                        dict(beam_arcsec=[11.76084,7.14528],beam_pa_deg=72.92),1,0.,3.5,gas_map=gas)
        self.assertNotIn("qumond_minus_halo_kms",result)
        self.assertAlmostEqual(result["continuity"]["residual_bend_kms"],0.)
        self.assertGreater(result["continuity"]["knot_rms_kms"],0.)
