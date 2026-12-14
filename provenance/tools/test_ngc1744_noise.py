import unittest

import numpy as np

from ngc1744_beam_null import beam_weights, contrasts
from ngc1744_noise import moments, propagate


class NoiseTest(unittest.TestCase):
    def test_correlated_quadrature(self):
        # Three Gaussian nodes integrate products through fourth order exactly.
        nodes,weights = np.polynomial.hermite_e.hermegauss(3)
        z = np.array(np.meshgrid(nodes,nodes)).reshape(2,-1)
        p = np.outer(weights,weights).ravel()/(2*np.pi)
        mu = np.array([5.,-3.])
        a = np.array([[1.,0.],[.6,.3]])
        linear = np.array([[1.,1.],[1.,-1.]])
        squared = np.array([[2.,-2.],[.2,.8]])
        model = moments(mu,a@a.T,linear,squared)
        sigma = 2.7
        y = mu[:,None]+sigma*a@z
        x = np.vstack((linear@y,squared@y**2))
        mean = x@p
        centred = x-mean[:,None]
        cov = (centred*p)@centred.T
        np.testing.assert_allclose(mean[2:]-squared@mu**2,sigma**2*model["accel_bias"])
        np.testing.assert_allclose(cov[:2,:2],sigma**2*model["los_cov"])
        np.testing.assert_allclose(cov[:2,2:],sigma**2*model["los_accel_cov"])
        np.testing.assert_allclose(cov[2:,2:],sigma**2*model["accel_cov2"]+sigma**4*model["accel_cov4"])

    def test_shared_pixel_and_missing_light(self):
        x = np.array([[0.,0.],[1.,0.],[20.,0.]])
        w,valid = beam_weights(x,np.array([1.,2.,0.]),x,np.eye(2))
        np.testing.assert_allclose(w@np.ones(3),[1.,1.,0.])
        self.assertGreater((w@w.T)[0,1],0.)
        np.testing.assert_array_equal(valid,[True,True,False])

    def test_common_offset_and_missing_triplets(self):
        v = np.ones(286,dtype=bool)
        v[66] = False
        m = np.repeat([70.,-70.],143)
        common = np.ones((286,286))
        r = propagate(m,v,common)
        self.assertEqual(r["triplets_kpc"].shape,(6,3))
        np.testing.assert_allclose(r["los_cov"],0,atol=1e-25)
        self.assertGreater(r["accel_cov2"].max(),0)
        for key in ("centered_accel_bias","centered_accel_cov2","centered_accel_cov4","los_centered_accel_cov"):
            np.testing.assert_array_equal(r[key],0.)
        empty = propagate(m,~v,common)
        self.assertEqual(empty["accel_cov4"].shape,(0,0))


        self.assertEqual(empty["centered_accel_cov4"].shape,(0,0))

    def test_removed_signal(self):
        y = np.repeat([70.,-60.],143).reshape(2,13,11)
        rows = list(contrasts(y,0.))
        self.assertTrue(any(r["false_accel_m_s2"] != 0 for r in rows))
        self.assertTrue(all(r["centered_accel_m_s2"] == 0 for r in rows))

    def test_overlapping_centered_triplets(self):
        rng = np.random.default_rng(1744)
        m = rng.normal(0,10,286)+np.repeat([70.,-60.],143)
        m[66] = np.nan
        a = rng.normal(size=(286,2))
        model = propagate(m,np.isfinite(m),a@a.T)
        n = len(model["triplets_kpc"])

        def measure(y):
            rows = list(contrasts(y.reshape(2,13,11),0.))
            self.assertEqual(sum(r["centered_accel_m_s2"] is None for r in rows),9-n)
            return np.array([r[key] for key in ("los_sum_kms","centered_accel_m_s2")
                             for r in rows if r["complete"]])

        base = measure(m)
        np.testing.assert_allclose(measure(m+900.),base,rtol=1e-10)
        self.assertGreater(abs(base[n:]).max(),1e-14)
        nodes,weights = np.polynomial.hermite_e.hermegauss(3)
        p = np.outer(weights,weights).ravel()/(2*np.pi)
        for sigma in (1.,4.):
            x = np.stack([measure(m+sigma*(a@[i,j])) for i in nodes for j in nodes],axis=1)
            mean = x@p
            dev = x-mean[:,None]
            cov = (dev*p)@dev.T
            np.testing.assert_allclose(mean[n:]-base[n:],sigma**2*model["centered_accel_bias"],
                                       atol=1e-25)
            np.testing.assert_allclose(cov[:n,n:],sigma**2*model["los_centered_accel_cov"],
                                       atol=1e-25)
            np.testing.assert_allclose(cov[n:,n:],sigma**2*model["centered_accel_cov2"]
                                       +sigma**4*model["centered_accel_cov4"],atol=1e-37)


class FineBeamTest(unittest.TestCase):
    def test_nonuniform_pixels_rotated_beam(self):
        from scipy.sparse import csr_matrix
        from ngc1744_noise import beam_covariance
        beam = np.array([[3.,1.1],[1.1,2.]])
        xy = np.array([[.4,.8],[.5,.4],[8.,-1.],[2.,3.],[-1.,-.5]])
        w = np.array([[.2,.3,0.,.5,0.],[0.,0.,.7,0.,.3],[0.,0.,0.,0.,0.]])
        delta = xy[:,None]-xy[None,:]
        exact = np.exp(-.25*np.sum((delta@np.linalg.inv(beam))*delta,axis=-1))
        actual = beam_covariance(xy,beam,csr_matrix(w))
        np.testing.assert_allclose(actual,w@exact@w.T,atol=2e-6)
        self.assertGreaterEqual(np.linalg.eigvalsh(actual).min(),-1e-12)

    def test_shared_sky_across_blocks(self):
        from scipy.sparse import csr_matrix
        from ngc1744_noise import beam_covariance
        xy = np.zeros((2050,2))
        w = np.zeros((2,len(xy)))
        w[0,:2048] = 1/2048
        w[1,2048:] = .5
        np.testing.assert_allclose(beam_covariance(xy,np.eye(2),csr_matrix(w)),1.,atol=1e-12)
        with self.assertRaises(ValueError):
            beam_covariance(xy,-np.eye(2),csr_matrix(w))
