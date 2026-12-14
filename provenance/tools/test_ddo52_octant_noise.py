import unittest
import numpy as np
from ddo52_octant_noise import pixels, sky_covariance, centroid_noise


class Noise(unittest.TestCase):
    def test_subpixel_covariance_matches_all_translations(self):
        cube = np.random.default_rng(59).normal(size=(4,12,13))
        sample = pixels(np.array([[.5,.25],[1.25,.75],[10.5,8.25]]),cube.shape[1:])
        y,x,w = sample
        shifted = []
        for plane in cube:
            for i,j in np.ndindex(plane.shape):
                shifted.append(((np.roll(plane-plane.mean(),(i,j),(0,1))[y,x])*w).sum(axis=1))
        rms = np.sqrt(cube.var(axis=(1,2)).mean())
        result = sky_covariance(cube,range(4),sample,rms)
        np.testing.assert_allclose(result,np.cov(shifted,rowvar=False,bias=True),atol=1e-14)

    def test_velocity_noise_and_incomplete_ring(self):
        v = np.arange(4.,-5.,-1)
        spectra = np.zeros((24,9))
        spectra[:,4] = 20.
        def run(cov):
            return centroid_noise(spectra,v,np.ones(9),np.zeros(24),2.,cov,np.eye(9))
        row = run(np.eye(24))
        self.assertEqual(row["status"],"ok")
        np.testing.assert_allclose(row["ring_covariance_kms2"],np.eye(3)*10/400/8)
        t = np.log(2)/np.log(3)
        self.assertAlmostEqual(row["bend_sigma_kms"],np.linalg.norm([t-1,1.,-t])*np.sqrt(10/400/8))
        self.assertAlmostEqual(run(np.ones((24,24)))["bend_sigma_kms"],0.)
        spectra[23] = 0.
        row = run(np.eye(24))
        self.assertEqual(row["status"],"insufficient_flux")
        self.assertNotIn("bend_sigma_kms",row)
        self.assertEqual(row["rings"][2]["usable"],7)
        self.assertNotIn("alternating_sigma_kms",row["rings"][2])

    def test_nested_windows_share_channels(self):
        from ddo52_octant_noise import window_shift
        v = np.arange(-4.,5.)
        spectra = np.zeros((24,9))
        spectra[:,4] = 100.
        def estimate(h):
            return centroid_noise(spectra,v,np.ones(9),np.zeros(24),h,np.eye(24),np.eye(9),details=True)
        shift = window_shift(estimate(1.),estimate(2.),np.eye(24),np.eye(9))
        # Shared channels at +/-1 cancel, leaving only +/-2.
        np.testing.assert_allclose(shift["covariance_kms2"],np.eye(3)*8/100**2/8)
        same = window_shift(estimate(1.),estimate(1.5),np.eye(24),np.eye(9))
        self.assertEqual(same["bend_sigma_kms"],0.)
        spectra[8] = 0.
        partial = window_shift(estimate(1.),estimate(2.),np.eye(24),np.eye(9))
        self.assertNotIn("shift_kms",partial["rings"][1])
        self.assertNotIn("bend_shift_kms",partial)
