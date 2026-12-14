import unittest
import numpy as np

from ddo154_moments import velocity,decompose,score
from ddo154_sky import project


class MomentTests(unittest.TestCase):
    def test_conditional_variance(self):
        w = np.array([[1.,3.],[1.,1.]])
        v = np.array([[0.,4.],[2.,6.]])
        sigma = np.array([[2.,1.],[3.,4.]])
        column = lambda a:a.sum(axis=0)
        beam = lambda a:np.array([a@[.5,.5]])
        flux,(mean,b,l,i) = decompose(w,v,sigma,column,beam)
        np.testing.assert_allclose([flux,mean,b,l,i],[[3.],[10/3],[49/18],[5/6],[32/6]])
        np.testing.assert_allclose(b+l+i,np.average(v**2+sigma**2,weights=w)-mean**2)
        with self.assertRaises(ValueError):
            decompose(w*0,v,sigma,column,beam)

    def test_rotation(self):
        p = np.array([[10.,20.],[5.,8.],[4.,3.]])
        x = np.array([-25.,-5.,0.,10.,20.])
        v,d = velocity(abs(x),x,.5,p)
        np.testing.assert_allclose(v,[-4.,-1.25,0.,2.5,4.])
        np.testing.assert_allclose(d,[3.,4.,4.,4.,3.])

    def test_linear_shear(self):
        ctr = dict(gas_exp_scaleheight_code=.2/64,gas_taper_start_code=.1,gas_taper_end_code=.125,
                   surface_density_to_code_per_msun_pc2=.01,gas_helium_factor=1.33)
        p = np.array([[1.,500.],[.5,250.],[6.,6.]])
        x = np.array([-15.,0.,15.])
        for inc in (0.,60.):
            args = np.array([[0.,.0266],[.125,.0266]]),ctr,inc,(12.,8.,0.),1.5,x,x*0
            flux,(v,b,l,i) = project(*args,profile=p)
            np.testing.assert_array_equal(flux,project(*args))
            slope = .5*np.sin(np.radians(inc))
            np.testing.assert_allclose(v,x*slope,atol=1e-8)
            np.testing.assert_allclose(b,slope**2*144/(8*np.log(2)),atol=1e-7)
            np.testing.assert_allclose(l,0,atol=1e-8)
            np.testing.assert_allclose(i,36.)

    def test_global_offset_keeps_zero_width(self):
        x = np.arange(14.)
        report = score((300-x,x*0),(x,x*0,x*0,x*0+25),x//2,x%2==0)
        self.assertEqual(report["offset_kms"]["-1"],300.)
        self.assertEqual(report["rings"][0]["velocity_rms"]["-1"],0.)
        self.assertEqual(report["major"]["zero_width"],7)
        self.assertEqual(report["minor"]["width_rms"],5.)

    def test_fits_contract(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from astropy.io import fits
        from ddo154_moments import read_pair
        h = fits.Header(dict(OBJECT="DDO154",BUNIT="METR/SEC",VELREF=2,
                             CTYPE1="RA---TAN",CTYPE2="DEC--TAN"))
        valid = np.array([[True,False],[True,True]])
        with TemporaryDirectory() as tmp:
            base = Path(tmp)/"DDO154_R_X0_P_R.FITS"
            fits.writeto(base,valid.astype(float),h)
            for n in (1,2):
                path = Path(tmp)/f"DDO154_R_XMOM{n}.FITS"
                fits.writeto(path,np.where(valid,1000.*n,np.nan),h)
            np.testing.assert_equal(np.array(read_pair(base,valid,valid)),[[1.]*3,[2.]*3])
            with self.assertRaises(ValueError):
                read_pair(base,~valid,valid)
            fits.setval(path,"BUNIT",value="KM/SEC")
            with self.assertRaises(ValueError):
                read_pair(base,valid,valid)
