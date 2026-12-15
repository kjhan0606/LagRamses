import unittest
import numpy as np
from ddo154_ring_noise import covariance,fit,project,summarize


class RingNoise(unittest.TestCase):
    def test_derivative_includes_flux_and_shared_offset(self):
        rng = np.random.default_rng(13)
        r = np.repeat(np.arange(7),9)
        x = rng.uniform(-.8,.8,len(r))
        v = np.linspace(70,-70,81)
        dv = rng.uniform(1.,2.,len(v))
        noise = rng.normal(size=(len(v),len(r)))
        for sign in (-1,1):
            mean = 2.+sign*x*(r+26.)
            cube = np.exp(-.5*((v[:,None]-mean)/7.)**2)
            sol = fit(cube,v,dv,r,x)
            response = project(noise,sol,v,dv)
            delta = response[np.arange(len(v)),np.arange(len(v))].sum(axis=0)
            def perturbed(t):
                return abs(fit(cube+t*noise,v,dv,r,x)[0][1:])
            step = 1.e-6
            np.testing.assert_allclose(delta,(perturbed(step)-perturbed(-step))/(2*step),rtol=1.e-7)
        with self.assertRaises(ValueError):
            fit(cube,v,dv,r,x*0.)

    def test_direct_lag_sum(self):
        a = np.random.default_rng(22).normal(size=(9,13,4))
        for block in (1,3,5):
            expected = np.einsum("ijk,ijl->kl",a,a)/len(a)
            for d in range(1,block):
                pair = np.einsum("ijk,ijl->kl",a[:-d,:-d],a[d:,d:])/len(a)
                expected += (1.-d/block)*(pair+pair.T)
            np.testing.assert_allclose(covariance(a,block),expected,atol=1.e-13)

    def test_paired_reductions(self):
        a = np.random.default_rng(33).normal(size=(8,12,7))
        out = summarize(np.concatenate([a,-2*a],axis=2),5)
        np.testing.assert_allclose(out["same_ring_cross"],-1.)
        np.testing.assert_allclose(out["rms_kms"][7:],2*np.array(out["rms_kms"][:7]))
        self.assertGreater(np.linalg.eigvalsh(out["covariance_kms2"]).min(),-1.e-12)
        with self.assertRaises(ValueError):
            covariance(a,9)

    def test_two_windows_two_sides(self):
        import json
        import tempfile
        from pathlib import Path
        from unittest.mock import patch
        from astropy.io import fits
        from ddo154_ring_noise import run
        rng = np.random.default_rng(87)
        r = np.repeat(np.arange(7),8)
        x = np.tile(np.linspace(-.8,.8,8),7)
        v = np.arange(54,-54,-1)*2.5
        cube = np.exp(-.5*((v[:,None]-x*(35+r))/6)**2)
        cube += .0001*rng.normal(size=cube.shape)
        files = [dict(file=f"{k}.fits") for k in (0,1)]
        info = dict(files=files,velocity_kms=375+v,edges_kms=np.r_[v+1.25,v[-1]-1.25]+375,
                    sidebands={key:dict(channel_fits=np.flatnonzero((v*d>=90)&(v*d<=115))+1)
                               for key,d in (("high",1),("low",-1))})
        with tempfile.TemporaryDirectory() as tmp:
            for i,f in enumerate(files):
                fits.writeto(Path(tmp)/f["file"],(1+i)*cube.reshape(1,len(v),7,8))
            with patch("ddo154_ring_noise.footprint",return_value=(np.ones((7,8),bool),r,x)):
                result = run(Path(tmp),info)
        json.dumps(result,allow_nan=False)
        small,big = result["windows"]
        self.assertLess(len(small["channel_fits"]),len(big["channel_fits"]))
        for window in result["windows"]:
            for speed in window["rotation_kms"]:
                np.testing.assert_allclose(speed,35+np.arange(7),atol=.08)
            sides = window["sidebands"]
            self.assertNotEqual(sides["high"][0]["rms_kms"],sides["low"][0]["rms_kms"])
            for side in sides.values():
                self.assertEqual([row["block_channels"] for row in side],[1,3,5])
                for row in side:
                    np.testing.assert_allclose(row["same_ring_cross"],1.)
