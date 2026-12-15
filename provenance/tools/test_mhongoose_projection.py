import unittest

import numpy as np
from scipy.sparse import csr_matrix
from mhongoose_projection import (DIRECTIONS, RADII, SHAPE, beam, contrast, noise, put_los,
                                   vector_offset, los_speed)


class Differences(unittest.TestCase):
    def test_envelopes(self):
        from mhongoose_envelopes import report,FAMILIES
        from mhongoose_odd import OBJECTS
        groups = [dict(galaxy=g,origin=c) for g in OBJECTS for c in ("p3","kin") for _ in range(8)]
        models = ["qumond","empirical",*FAMILIES["halo"]]
        val = np.ones((48,2,20,3,2,9))
        val[:,0:2,0] = 2.
        val[0] += 1.5
        val[1,:,0,:,:,3] = np.nan
        val[2,0,0,0,:,2] = 5.
        ok = np.ones((48,9),bool)
        ok[3,4] = False
        missing = np.zeros((48,2,20),bool)
        missing[1,0,5] = True
        val[1,0,5] = np.nan
        data = (groups,models,val,missing,ok,np.tile(np.eye(18),(48,1,1)),np.ones((48,2,9)))
        rows = [r for r in report(data) if r["galaxy"]==OBJECTS[0] and r["centre"]=="p3" and
                r["frame"]=="both" and r["observable"]=="beam" and r["control"]=="halo"
                and r["statistic"]=="step"]
        self.assertEqual(len(rows),9)
        self.assertEqual(rows[0]["paired_margin"],1.)
        self.assertEqual(rows[0]["margin"],-.5)
        self.assertEqual(rows[0]["uncalibrated"],1)
        self.assertFalse(rows[3]["valid"])
        self.assertFalse(rows[4]["valid"])
        self.assertTrue(rows[8]["valid"])

    def test_angular_symmetries(self):
        coords = RADII[:,None,None,None]*DIRECTIONS
        rng = np.random.default_rng(8)
        g = rng.normal(size=SHAPE)
        change = vector_offset(coords,np.array([5.,12.]))
        spherical = rng.random((13,1,1))
        np.testing.assert_allclose(contrast(g+change+spherical),contrast(g),atol=1e-13)
        np.testing.assert_allclose(contrast(g+85.,1),contrast(g,1),atol=1e-13)
        r = RADII[:,None,None]
        proj = DIRECTIONS[:,:,0]
        a = los_speed(30.+g,r,proj)
        b = los_speed(30.+g+change,r,proj)
        self.assertGreater(abs(contrast(a,1)-contrast(b,1)).max(),1.)

    def test_sign_and_weight(self):
        v = np.zeros(SHAPE)
        v[4,0] = 2.
        step,bend = contrast(v)
        self.assertEqual(step[0],2.)
        self.assertEqual(step[4],-2.)
        self.assertEqual(bend[2],2.)
        self.assertLess(bend[0],0)
        v[:,0] = np.log(RADII)[:,None]
        np.testing.assert_allclose(contrast(v)[1],0.,atol=1e-14)

    def test_invalid_sightline(self):
        n = np.prod(SHAPE)
        weights = np.zeros((n,2))
        weights[:,0] = 1.
        weights[0,1] = 1e-12
        result = put_los(csr_matrix(weights),np.ones(n,bool),np.array([2.,np.nan]))
        self.assertTrue(np.isnan(result[0,0,0]))
        self.assertEqual(np.isfinite(result).sum(),n-1)
        self.assertTrue(np.isnan(contrast(result)[0,0]))

    def test_beam_covariance(self):
        meta = dict(inc_deg=0.,pa_deg=45.,kpc_arcsec=1.,
                    radio={"a":dict(restoring_beam_arcsec=[4.,4.],restoring_beam_pa_deg=15.)})
        c = beam(meta,"a")
        np.testing.assert_allclose(c,np.eye(2)*2/np.log(2),atol=1e-14)
        coords = RADII[:,None,None,None]*DIRECTIONS
        covariance = noise(coords,c)
        self.assertEqual(covariance.shape,(18,18))
        self.assertGreater(np.min(np.linalg.eigvalsh(covariance)),-1.e-12)
        self.assertLess(covariance[0,4],0.)
        np.testing.assert_allclose(noise(coords,c/1e4)[0,0],4/11,atol=1.e-12)


if __name__=="__main__":
    unittest.main()
