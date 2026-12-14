import unittest
import numpy as np

from chart_cells import geometry,realize,divergence


class CellTest(unittest.TestCase):
    def test_oblique_restriction(self):
        for mode in ((2,0,0),(0,-1,0),(0,0,3),(-1,2,3)):
            coarse,faces = geometry(mode,8)
            fine,subfaces = geometry(mode,16)
            np.testing.assert_allclose(coarse,fine.reshape(8,2,8,2,8,2).mean(axis=(1,3,5)),atol=1.e-14)
            for j in range(3):
                selector = [slice(None)]*6
                selector[5-2*j] = slice(1,2)
                lower = subfaces[...,j].reshape(8,2,8,2,8,2)[tuple(selector)].mean(axis=(1,3,5))
                np.testing.assert_allclose(faces[...,j],lower,atol=1.e-14)

    def test_two_sectors(self):
        mode = (-2,3,1)
        state = np.r_[.2,-.3,.8,-.1,np.zeros(8)]
        force = np.array([-.6,.5])
        sectors = realize(mode,16,state,force)
        z,y,x = (np.indices((16,)*3)+.5)/16
        phase = 2*np.pi*(-2*x+3*y+z)
        # Recover amplitudes from independently sampled Fourier coefficients.
        basis = np.cos(phase)*np.prod(np.sinc(np.array(mode)/16))
        for j,s in enumerate(sectors):
            for field,amp in ((s["count"],state[j]),(s["count_rate"],state[2+j]),
                              (-divergence(s["acceleration"]),force[j])):
                self.assertLess(abs(field.mean()),1.e-13)
                self.assertAlmostEqual((field*basis).sum()/(basis*basis).sum(),-2*np.pi*np.sqrt(14)*amp)

    def test_guards(self):
        for mode in ((0,0,0),(0,-4,0),(1.,0.,0.)):
            with self.assertRaises(ValueError):
                geometry(mode,8)
        with self.assertRaises(ValueError):
            realize((1,2,0),8,np.ones(12),[0,np.nan])
