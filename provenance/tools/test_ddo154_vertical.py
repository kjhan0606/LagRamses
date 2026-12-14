import unittest
from unittest.mock import patch

import numpy as np

from ddo154_vertical import halo_force, moments, quadrature, restoring


class ColumnTest(unittest.TestCase):
    def test_harmonic(self):
        for h in (.2,.65):
            for cell in (.25,.125,.0625):
                z,w = quadrature(h,cell)
                n = int(16*h/cell)+8
                zc = cell*(np.arange(n)+.5)
                phi = np.broadcast_to(.5*zc**2,(n,n,n))
                f = restoring(phi,np.array([.5,1.]),z,cell,3.)
                np.testing.assert_allclose(f,np.broadcast_to(9*z,f.shape),atol=1.e-10)
                data = moments(f,z,w,h,0.)
                def expected(x):
                    return 3*h*np.sqrt(2-(x*x+2*x+2)*np.exp(-x))
                np.testing.assert_allclose(data["required_kms"],expected(16),rtol=1.e-10)
                np.testing.assert_allclose(data["increment_12_to_16h_kms"],expected(16)-expected(12),atol=1.e-11)

    def test_halo_projection(self):
        with patch("ddo154_vertical.dm_v2",return_value=25.):
            f = halo_force(np.array([3.]),np.array([0.,4.]),
                           dict(dmo_m200c_msun=1.,r200c_kpc=10.,c200c=5.))
        np.testing.assert_allclose(f,[[0.,4.]])

    def test_invalid(self):
        with self.assertRaises(ValueError):
            restoring(np.zeros((8,8,8)),np.array([2.]),np.array([6.]),1.,1.)
        with self.assertRaises(ValueError):
            moments(np.array([[-1.]]),np.array([1.]),np.array([1.]),.2,0.)
