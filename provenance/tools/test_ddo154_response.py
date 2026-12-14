import unittest
import numpy as np

from ddo154_response import compare,extract,NODES,response
from ddo154_sky import project


class Response(unittest.TestCase):
    def test_full_projection(self):
        ctr = dict(gas_exp_scaleheight_code=.65/64,gas_taper_start_code=.115,gas_taper_end_code=.125,
                   surface_density_to_code_per_msun_pc2=.01,gas_helium_factor=1.33)
        x = np.array([-175.,0.,125.,250.])
        y = np.array([40.,20.,-5.,60.])
        speed = 30+5*np.sin(NODES/30)
        profile = (NODES,speed,np.ones_like(speed)*6.)
        args = np.array([[0.,.0266],[.125,.001]]),ctr,65.,(15.,9.,25.),3.,x,y
        flux,stats,(matrix,outside) = project(*args,profile=profile,transfer=True)
        np.testing.assert_allclose(matrix@speed,stats[0],atol=1e-10)
        self.assertTrue(np.all((outside>=0)&(outside<=1)))
        self.assertGreater(outside[1],outside[0])

    def test_endpoints(self):
        x = np.array([-420.,-390.,0.,30.,60.,75.])
        mat,frac = response(abs(x),x,1.,np.ones_like(x),lambda a:a,lambda a:a,np.ones_like(x))
        np.testing.assert_allclose(mat@np.arange(1.,13.),[-12,-12,0,.5,1,1.5])
        np.testing.assert_equal(frac,[1,0,1,1,0,0])

    def test_recovery(self):
        rings = np.repeat(np.arange(7),3)
        axis = np.tile([-.9,.3,.8],7)
        mat = np.eye(12)[rings+2]*axis[:,None]
        speed = np.arange(20.,32.)
        va = np.arange(3.,15.)
        w = np.diff(np.eye(7),axis=0)[:2]
        cases = {(.2,64,256):{"qumond":speed**2+va**2}}
        for sense in (-1,1):
            obs = 300+sense*mat@speed
            out = compare((cases,w,va),.2,(mat,axis*0),obs,rings,axis)
            self.assertEqual(out["sense"],sense)
            self.assertAlmostEqual(out["systemic_kms"],300.)
            self.assertGreater(out["models"][0]["velocity_rms_kms"],.1)
            row = out["models"][1]
            self.assertAlmostEqual(row["velocity_rms_kms"],0.)
            np.testing.assert_allclose(row["bend_residual_dex"],0.,atol=1e-13)
            np.testing.assert_allclose(row["projection_change_dex"],0.,atol=1e-13)
        with self.assertRaises(ValueError):
            extract(rings,axis*0,obs)
        with self.assertRaises(ValueError):
            compare((cases,w,va*100),.2,(mat,axis*0),obs,rings,axis)

    def test_library_checks(self):
        from unittest.mock import patch
        from pathlib import Path
        import json
        from ddo154_response import library
        from ngc2403_external_halo import dm_v2
        table = np.zeros((26,12))
        table[:,0] = np.arange(15,391,15)
        table[:,[2,4,6]] = [24.,7.,25.]
        labels = ("sparc_m_l_0p5","zhang_photometry")
        halo = dict(dmo_m200c_msun=1e10,r200c_kpc=50,c200c=10,
                    stellar_offset_dex=0,concentration_offset_dex=0)
        anchors = {label:[halo] for label in labels}
        h = dict(distance_mpc=4.04,observations=dict(SPARC=dict(anchors=anchors)))
        r = NODES*.02
        dark = dm_v2(r,1e10,50,10)
        metric = dict(qumond=0.,nominal_nfw=np.linalg.norm(np.log10(625/(100+dark[2:9]))))
        scores = {label:dict(diagonal=dict(full=metric)) for label in labels}
        settings = [dict(height_kpc=height,box_kpc=b,mesh=n,baryon_kms=[10.]*12,
                         qumond_kms=[25.]*12,scores=dict(circular=scores))
                    for height in (.2,.65) for b,n in ((64,256),(64,512),(64,1024),(128,1024))]
        obs = dict(rotation=dict(speed_kms=[24.]*7),circular=dict(speed_kms=[25.]*7,
                   cov_dex2=dict(diagonal=np.eye(7).tolist())))
        a = dict(settings=settings,field_radii_kpc=r.tolist(),scored_indices=list(range(2,9)),
                 weights=np.diff(np.eye(7),axis=0)[:2].tolist(),observations=obs)
        def run():
            with patch.object(Path,"read_text",side_effect=[json.dumps(a),json.dumps(h)]):
                return library(.02,table)
        self.assertEqual(len(run()[0]),8)
        table[7,4]=2.
        with self.assertRaises(ValueError):
            run()
        table[7,4]=7.
        halo["dmo_m200c_msun"] *= 2
        with self.assertRaises(AssertionError):
            run()
