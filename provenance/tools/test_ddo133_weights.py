import unittest
import numpy as np
from ddo133_weights import harmonic, rays, SINE, operators, ANGLES, OUTER


class WeightTest(unittest.TestCase):
    def test_systemic_and_radial(self):
        phi = np.arange(ANGLES)*2*np.pi/ANGLES
        profile = 20.+np.arange(len(OUTER))
        los = 123.+SINE*(profile[:,None]*np.cos(phi)+17*np.sin(phi))
        for s in (1,2,4):
            np.testing.assert_allclose(harmonic(ANGLES,s)@los.ravel(),profile,atol=1.e-12)

    def test_narrow_beam(self):
        pos = rays().reshape(-1,2).T
        xy,t = operators(pos,np.ones(pos.shape[1]),np.eye(2)*1.e-6)
        r = np.hypot(*xy)
        np.testing.assert_allclose(t@r,np.tile(r.reshape(6,-1)[:,0],(3,1)),rtol=1.e-12)
        with self.assertRaises(ValueError):
            operators(pos[:,:-1],np.ones(pos.shape[1]-1),np.eye(2)*1.e-6)


if __name__=="__main__":
    unittest.main()
