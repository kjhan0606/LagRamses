import unittest
import numpy as np

from ddo154_balance import kernels,balance,evaluate


class Pressure(unittest.TestCase):
    def test_linear_pressure_and_constant_offset(self):
        r = np.linspace(1,7,21)
        mass,p = kernels(r,np.array([[0.,2.],[8.,2.]]),[2.,4.,6.],1.)
        np.testing.assert_allclose(p@np.ones_like(r),0.,atol=1e-13)
        np.testing.assert_allclose(p@(20.-2*r),2*(mass@r),rtol=1e-12)
        out = balance(mass,p,100+r,20.-2*r,100-r)
        np.testing.assert_allclose(out["minus_observed_v2"],0.,atol=1e-12)
        np.testing.assert_allclose(p@r,-mass@r,atol=1e-12)

    def test_surface_density_step(self):
        # At R=3 the jump from 2 to 1 contributes 3^2 times the unit variance.
        r = np.arange(1.,6.)
        gas = np.array([[0.,2.],[3-1e-7,2.],[3+1e-7,1.],[6.,1.]])
        m,p = kernels(r,gas,[3.],1.)
        norm = 3*3*8/15-1/6
        self.assertAlmostEqual(p.sum(),9/norm,places=10)
        self.assertEqual(balance(m,p,r*0+1,r*0+2,r)["nonpositive_indices"],[0])
        with self.assertRaises(ValueError):
            kernels(r,gas,[1.],1.)

    def test_native_windows(self):
        t = np.zeros((26,12))
        t[:,0] = np.arange(15,391,15)
        t[:,[2,4,8]] = [30.,6.,8.]
        r = t[3:24,0]*4040*np.pi/648000
        out = evaluate(r,np.array([[0.,5.],[8.,5.]]),t,{"qumond":(900+r,50-r)})
        for case in out["windows"]:
            rows = case["models"]["qumond"]
            np.testing.assert_allclose(case["published_drift_v2"],36.)
            np.testing.assert_allclose(rows["vertical_equilibrium"]["minus_observed_v2"],0.,atol=1e-11)
            np.testing.assert_allclose(rows["iorio_dispersion"]["pressure_v2"],0.,atol=1e-11)
