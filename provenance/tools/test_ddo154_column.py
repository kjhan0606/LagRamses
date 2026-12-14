import unittest
from unittest.mock import patch
import numpy as np

from ddo154_column import distances, halo_v2, radial_v2, speeds
from ddo154_vertical import quadrature
from ngc2403_fr02_periodic_boxes import KPC_CM, ring_speeds


class RadialTest(unittest.TestCase):
    def test_vertical_variation(self):
        cell = .1
        x = (np.arange(48)+.5)*cell
        r = np.array([.7,1.1,2.2])
        z,w = quadrature(.2,cell)
        phi = .5*(x[:,None,None]**2+x[None,:,None]**2)*(1+x**2)
        fields = radial_v2(phi,r,z,cell,2.)
        expected = 4*r[:,None]**2*np.interp(z,x,1+x*x)
        np.testing.assert_allclose(fields[2],expected,rtol=1.e-12)
        v = speeds(fields,z,w,.2)
        np.testing.assert_allclose(v["midplane_mean"],2*r*np.sqrt(1+x[0]**2))
        np.testing.assert_allclose(v["column_16h"],2*r*np.sqrt(1+2*.2**2),rtol=.002)
        self.assertTrue(np.all(v["column_16h"]>v["column_12h"]))

    def test_same_as_full_mirrored_plane(self):
        x = np.arange(36)+.5
        phi = (x[:,None,None]**4+1.8*x[None,:,None]**2+x**2)
        r = np.array([.75,4.,7.3,8.2])
        median,mean,_ = radial_v2(phi,r,np.array([0.,.4]),1.,1.)
        speed = ring_speeds(phi,r,KPC_CM,KPC_CM/1.e5,dx=1.)
        np.testing.assert_allclose(median,speed**2,rtol=1.e-12)
        self.assertGreater(np.max(abs(median-mean)),1.)

    def test_projection(self):
        with patch("ddo154_column.dm_v2",return_value=25.):
            halo = dict(dmo_m200c_msun=1.,r200c_kpc=2.,c200c=4.)
            np.testing.assert_allclose(halo_v2(np.array([3.]),np.array([0.,4.]),halo),[[25.,9.]])

    def test_free_speed_scale(self):
        v = np.array([20.,30.,40.])
        cov = np.eye(3)+.2
        obs = dict(speed_kms=2*v,cov_dex2={"test":cov})
        self.assertAlmostEqual(distances(v,obs)["test"],0.)
        obs["speed_kms"][1] *= 10.
        self.assertAlmostEqual(distances(v,obs)["test"],np.sqrt(8/3))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            radial_v2(np.zeros((8,8,8)),np.array([1.]),np.array([6.]),1.,1.)
