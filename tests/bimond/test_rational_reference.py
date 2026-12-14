import unittest

import numpy as np

from rational_reference import FOURPI, fourth_order_force, periodic_poisson, solve


def fixture(n):
    dx = 2*np.pi/n
    xyz = (np.indices((n,)*3)+.5)*dx
    amp = np.array([1.,.6,.4])[:,None,None,None]
    # d=sum_i A_i cos(x_i). H is diagonal. Differentiate the continuum flux
    # directly, independent of the numerical stencil and its normalization.
    grad = -amp*np.sin(xyz)
    hessian = -amp*np.cos(xyz)
    mag = np.linalg.norm(grad,axis=0)
    a0 = .25
    div = mag/(1+mag)*hessian.sum(axis=0)+(grad**2*hessian).sum(axis=0)/(mag*(1+mag)**2)
    base = 1+.1*np.cos(xyz[0]+xyz[1])
    return base+div/(2*FOURPI),base-div/(2*FOURPI),dx,a0,-grad


class RationalTest(unittest.TestCase):
    def test_manufactured_continuum_mixed_modes(self):
        errors = []
        for n in (8,16):
            a,b,dx,a0,target = fixture(n)
            fields = solve(a,b,dx,a0)
            self.assertLess(fields.relative_residual,1.e-9)
            self.assertAlmostEqual(fields.difference_potential.mean(),0.)
            np.testing.assert_allclose(fields.ordinary+fields.twin,
                fourth_order_force(periodic_poisson(a+b,dx),dx),atol=1.e-13)
            errors.append(np.linalg.norm(fields.ordinary-fields.twin-target)/np.linalg.norm(target))
        self.assertLess(errors[1],.4*errors[0])
        self.assertLess(errors[1],.025)

    def test_plane_flux_across_acceleration_regimes(self):
        # Periodic plane symmetry fixes the difference flux at every face.
        # For x=2 the positive EH solution has y=4 and sector forces 3,-1.
        n = 16
        dx = 1/n
        for peak in (2.e-6,2.,2.e4):
            flux = peak*np.sin(2*np.pi*(np.arange(n)+1)/n)
            rho = (flux-np.roll(flux,1))/(dx*FOURPI)
            a = np.broadcast_to((rho+2*peak)[:,None,None],(n,)*3)
            field = solve(a,np.zeros_like(a),dx,1.,tol=1.e-10)
            phi = field.difference_potential[:,0,0]
            y = (np.roll(phi,-1)-phi)/dx
            expected = .5*(flux+np.sign(flux)*np.sqrt(flux**2+16*abs(flux)))
            # At nodes the inverse flux is only Holder continuous.
            valid = abs(flux)>peak*1.e-10
            np.testing.assert_allclose(y[valid],expected[valid],rtol=2.e-8)
            if peak==2:
                self.assertAlmostEqual((flux[3]+y[3])/2,3.)
                self.assertAlmostEqual((flux[3]-y[3])/2,-1.)

    def test_swap_equal_and_failure(self):
        a,b,dx,a0,_ = fixture(8)
        same = solve(a,a,dx,a0)
        self.assertEqual(same.iterations,0)
        np.testing.assert_array_equal(same.ordinary,same.twin)
        np.testing.assert_allclose(same.ordinary,fourth_order_force(periodic_poisson(a,dx),dx))
        ab,ba = solve(a,b,dx,a0),solve(b,a,dx,a0)
        np.testing.assert_allclose(ab.ordinary,ba.twin,atol=1.e-13)
        np.testing.assert_allclose(ab.twin,ba.ordinary,atol=1.e-13)
        with self.assertRaisesRegex(ArithmeticError,"Unconverged"):
            solve(a,b,dx,a0,max_steps=1)
        with self.assertRaises(ValueError):
            solve(a,-b,dx,a0)
