import unittest
import numpy as np
from ddo154_beam_match import matching_kernel, extract


class Beam(unittest.TestCase):
    def setUp(self):
        self.matrix = np.diag([-1.,1.])/3600
        self.source = [6/3600,4/3600,0.]
        self.target = [12/3600,10/3600,45.]
        self.kernel, self.info = matching_kernel(self.source,self.target,self.matrix)

    def test_position_angle_pixel_flip_and_flux(self):
        expected = np.array([[122-16,-22],[-22,122-36]])/(8*np.log(2))
        np.testing.assert_allclose(self.info["kernel_cov_xy_pixels2"],expected)
        self.assertAlmostEqual(self.kernel.sum(),5.)
        y,x = np.mgrid[-90:91,-90:91]
        source = np.exp(-4*np.log(2)*((x/4)**2+(y/6)**2))
        target = np.exp(-2*np.log(2)*(((y-x)/12)**2+((y+x)/10)**2))
        mask = (abs(x)<45)&(abs(y)<45)
        actual = extract(source[None],mask,self.kernel)[0]
        np.testing.assert_allclose(actual,target[mask],atol=1.e-10)

    def test_filter_before_mask_and_no_channel_mixing(self):
        cube = np.zeros((2,101,101))
        cube[1,50,51] = 1.
        mask = np.zeros((101,101),bool)
        mask[50,50] = True
        d = self.info["radius_pixels"]
        np.testing.assert_allclose(extract(cube,mask,self.kernel)[:,0],[0,self.kernel[d,d-1]])
        mask[0,0] = True
        with self.assertRaises(ValueError):
            extract(cube,mask,self.kernel)

    def test_refuse_deconvolution(self):
        with self.assertRaises(ValueError):
            matching_kernel(self.target,self.source,self.matrix)

    def test_noiseless_weightings_recover_common_velocity_pattern(self):
        from ddo154_ring_noise import fit
        rng = np.random.default_rng(1729)
        velocity = np.arange(-80.,81.,4.)
        mask = np.zeros((161,161),bool)
        mask[50:111,50:111] = True
        y,x = np.mgrid[-80:81,-80:81]
        ring = (abs(y[mask])//5).clip(max=6)
        axis = x[mask]/30
        v = x*(1+.15*np.cos(y/4))
        cube = np.exp(-.5*((velocity[:,None,None]-v)/6)**2)
        cube *= rng.uniform(.9,1.1,x.shape)
        # Independent direct convolution on the whole field for selected pixels.
        from scipy.signal import convolve2d
        filtered = extract(cube,mask,self.kernel)
        def solve(data):
            return fit(data,velocity,np.full(len(velocity),4.),ring,axis)[0]
        flux = convolve2d(cube.sum(axis=0),self.kernel,mode="same")[mask]
        moment = convolve2d(np.einsum("i,ijk->jk",velocity,cube),self.kernel,mode="same")[mask]
        design = np.column_stack([np.ones(len(axis)),axis[:,None]*(ring[:,None]==np.arange(7))])
        expected = np.linalg.solve(design.T @ (flux[:,None]*design),design.T @ moment)
        np.testing.assert_allclose(solve(filtered),expected,atol=1e-10)
        self.assertGreater(np.linalg.norm(solve(cube[:,mask])-expected),.1)

    def test_three_paired_extractions(self):
        from astropy.io import fits
        from astropy.wcs import WCS
        import tempfile
        from pathlib import Path
        from unittest.mock import patch
        from ddo154_ring_noise import run
        wcs = WCS(naxis=4)
        wcs.wcs.ctype = ["RA---TAN","DEC--TAN","FREQ","STOKES"]
        wcs.wcs.cdelt = [-1/3600,1/3600,1,1]
        y,x = np.mgrid[-60:61,-60:61]
        mask = (abs(y)<21)&(abs(x)<21)
        r = abs(y[mask])//3
        axis = x[mask]/20
        v = np.arange(54,-54,-1)*2.5
        cube = np.exp(-.5*((v[:,None,None]-x*(1+.15*np.cos(y/4)))/6)**2)
        cube += np.random.default_rng(13).normal(0,1e-4,cube.shape)
        files = [dict(file=f"{i}.fits",beam_deg=b) for i,b in enumerate((self.target,self.source))]
        info = dict(files=files,velocity_kms=375+v,edges_kms=np.r_[v+1.25,v[-1]-1.25]+375,
                    sidebands={"high":dict(channel_fits=list(range(9,18)))})
        with tempfile.TemporaryDirectory() as folder:
            for record in files:
                fits.writeto(Path(folder)/record["file"],cube[None],wcs.to_header())
            with patch("ddo154_ring_noise.footprint",return_value=(mask,r,axis)):
                native, matched = run(Path(folder),info,matched=True)
        for a,b,c in zip(native["windows"],matched["common"]["windows"],matched["smoothing"]["windows"],strict=True):
            self.assertEqual(a["rotation_kms"][0],b["rotation_kms"][0])
            self.assertEqual(a["rotation_kms"][1],c["rotation_kms"][0])
            self.assertEqual(b["rotation_kms"][1],c["rotation_kms"][1])
            self.assertNotEqual(c["rotation_kms"][0],c["rotation_kms"][1])
            for j in range(3):
                def cov(pair):
                    return np.array(pair["sidebands"]["high"][j]["covariance_kms2"])
                np.testing.assert_allclose(cov(b)[7:,7:],cov(c)[7:,7:])
                np.testing.assert_allclose(cov(a)[7:,7:],cov(c)[:7,:7])
