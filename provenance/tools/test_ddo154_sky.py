import unittest
import numpy as np

from ddo154_sky import axes,metrics,project,spread


class Sky(unittest.TestCase):
    def test_minor_axis_and_elliptical_beam(self):
        img = np.zeros((401,401))
        img[200,200]=1
        y,x = np.mgrid[-200:201,-200:201]*.5
        for angle in (0,35,90,-80):
            v = spread(img,.5,4.,(12.,5.,angle))
            self.assertAlmostEqual(v.sum(),1.,places=7)
            a = np.radians(angle)
            s,t = np.array([12.,5.])**2/(8*np.log(2))
            self.assertAlmostEqual((v*x*x).sum(),s*np.cos(a)**2+t*np.sin(a)**2,places=5)
            self.assertAlmostEqual((v*x*y).sum(),(s-t)*np.cos(a)*np.sin(a),places=5)
            self.assertAlmostEqual((v*y*y).sum(),s*np.sin(a)**2+t*np.cos(a)**2+2*4**2,delta=.03)

    def test_thin_and_face_on(self):
        ctr = dict(gas_exp_scaleheight_code=.2/64,gas_taper_start_code=.1,gas_taper_end_code=.125,
                   surface_density_to_code_per_msun_pc2=.01,gas_helium_factor=1.33)
        profile = np.array([[0.,.0266],[.125,.0266]])
        for angle in (0.,60.):
            val = project(profile,ctr,angle,(12.,10.,15.),1.5,np.array([0.,15.]),np.array([0.,-5.]))
            np.testing.assert_allclose(val,2./np.cos(np.radians(angle)),rtol=1.e-6)
        np.testing.assert_allclose(axes(1.,0.,90.),[1,0],atol=1.e-12)

    def test_scale(self):
        obs = np.arange(1.,11.)
        out = metrics(obs,obs*.5)
        self.assertEqual(out["gain"],2.)
        self.assertEqual(out["shape_rms"],0.)
        with self.assertRaises(ValueError):
            metrics(obs,-obs)

    def test_shared_mask_and_sector_partition(self):
        from unittest.mock import patch
        from pathlib import Path
        import json
        import ddo154_sky as sky
        ctr = dict(distance_mpc=4.04,gas_exp_scaleheight_code=.2/64,gas_helium_factor=1.33)
        thick = dict(ctr,gas_exp_scaleheight_code=.65/64)
        xy = np.mgrid[-320:321:10,-320:321:10].astype(float)
        maps = [np.ones_like(xy[0]) for _ in range(2)]
        maps[0][20,20]=0.
        maps[1][21,21]=0.
        header = dict(HISTORY=["AIPS CLEAN BMAJ= 0.004 BMIN= 0.003 BPA= 40.0"])
        with patch.object(Path,"read_text",side_effect=[json.dumps(ctr),json.dumps(thick)]), \
             patch.object(sky.np,"loadtxt",return_value=None), \
             patch.object(sky,"read_map",side_effect=[(m,xy,100.,200.) for m in maps]), \
             patch.object(sky.fits,"getheader",return_value=header), \
             patch.object(sky,"project",side_effect=lambda g,c,i,b,s,x,y:np.ones_like(x)):
            report = sky.run(Path("."))
        self.assertEqual(len(report["cases"]),48)
        self.assertEqual(report["support_pixels"]-report["common_pixels"],2)
        for case in report["cases"]:
            self.assertEqual(sum(x["pixels"] for x in case["sectors"].values()),case["pixels"])
            self.assertEqual(sum(x["pixels"] for x in case["rings"]),case["pixels"])
