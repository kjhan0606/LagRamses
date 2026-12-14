import unittest
import numpy as np

from ngc1744_beam_null import covariance, smooth, experiment, contrasts


class BeamTest(unittest.TestCase):
    def test_covariance(self):
        matrix = covariance(dict(restoring_beam_pa_deg=162.,restoring_beam_arcsec=[10.,4.]))
        expected = np.diag([100.,16./np.cos(np.deg2rad(62))**2])/(8*np.log(2))
        np.testing.assert_allclose(matrix,expected,atol=1e-13)

    def test_kernel(self):
        x = np.array([[0.,0.],[1.,2.]])
        cov = np.array([[1.,.5],[.5,2.]])
        weight = 3*np.exp(-.5*x[1]@np.linalg.inv(cov)@x[1])
        result = smooth(x,np.array([1.,3.]),np.array([0.,1.]),x,cov)
        self.assertAlmostEqual(result[0],weight/(1+weight))
        with self.assertRaises(ValueError):
            smooth(x,np.ones(2),np.ones(2),x,-cov)

    def test_asymmetric_light(self):
        points = np.mgrid[-240:241:5,-160:161:5].reshape(2,-1).T
        x,y = points.T
        flux = 1+8*np.exp(-((x-87)**2+y*y)/300)
        rows = list(experiment(points,flux,np.diag([100.,200.]),[0.,0.],100.,64.))
        self.assertEqual(len(rows),54)
        self.assertTrue(all(row["complete"] for row in rows))
        self.assertGreater(max(abs(row["los_sum_kms"]) for row in rows[:9]),.01)
        for row in rows[27:36]:
            self.assertLess(abs(row["false_accel_m_s2"]),1e-23)
            self.assertLess(abs(row["los_sum_kms"]),1e-11)
        for i in range(9):
            self.assertAlmostEqual(rows[i]["los_sum_kms"],rows[i+9]["los_sum_kms"])
            self.assertAlmostEqual(rows[i]["los_sum_kms"],rows[i+18]["los_sum_kms"])

    def test_incomplete(self):
        los = np.zeros((2,13,11))
        los[0,6,0] = np.nan
        rows = list(contrasts(los,0.))
        self.assertEqual(sum(not row["complete"] for row in rows),3)
        self.assertIsNone(rows[4]["false_accel_m_s2"])

    def test_centre_error(self):
        points = np.mgrid[-250:251:5,-170:171:5].reshape(2,-1).T
        rows = list(experiment(points,np.ones(len(points)),np.diag([100.,200.]),[10.,0.],100.,64.))
        self.assertGreater(max(abs(r["los_sum_kms"]) for r in rows[27:36]),.01)
        for a,b in zip(rows[:9],rows[27:36]):
            self.assertAlmostEqual(a["los_sum_kms"],b["los_sum_kms"])
