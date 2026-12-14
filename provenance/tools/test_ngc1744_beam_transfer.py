import unittest

import numpy as np

from ngc1744_beam_transfer import transfer, velocities
from ngc1744_forces import midplane, sample, RADII, PHI
from ngc1744_beam_null import KPC_PER_ARCSEC, M_PER_KPC


class BeamTransferTest(unittest.TestCase):
    def setUp(self):
        self.report = dict(mesh=64,box_kpc=32.,m200_msun=1e11,r200_kpc=100.,c200=10.)
        self.plane = -(np.indices((64,64))-31.5)*1.e-11
        self.planes = dict(resolved_newton=self.plane,resolved_qumond=self.plane*2)

    def test_midplane(self):
        force = np.random.default_rng(1).normal(size=(3,64,64,64))
        geometry = dict(unit_length_cm=32*M_PER_KPC*100)
        self.planes["resolved_qumond"] = midplane(force,geometry)
        points = (RADII[:,None,None]/KPC_PER_ARCSEC)*np.stack((np.cos(PHI),np.sin(PHI)),axis=1)
        los,_ = velocities(points.reshape(-1,2),self.planes,"resolved",self.report)
        g = sample(force,RADII,geometry)[0][0]
        expected = np.sqrt(np.where(g>0,g,np.nan)*RADII[:,None]*M_PER_KPC)*np.sin(np.deg2rad(62))*np.cos(PHI)/1000
        np.testing.assert_allclose(los["qumond"].reshape(g.shape),expected,atol=1e-11)

    def test_symmetric_and_invalid(self):
        points = np.mgrid[-240:241:5,-150:151:5].reshape(2,-1).T
        def rows():
            return list(transfer(points,np.ones(len(points)),self.planes,"resolved",self.report,np.diag([100.,180.])))
        result = rows()
        self.assertEqual(len(result),18)
        for row in result:
            self.assertLess(abs(row["smoothed_gap_accel_m_s2"]),1e-23)
            self.assertLess(abs(row["smoothed_gap_los_kms"]),1e-10)
        self.planes["resolved_qumond"] *= -1
        self.assertTrue(all(row["smoothed_gap_los_kms"] is None for row in rows()))

    def test_out_of_bounds(self):
        speeds, outside = velocities(np.array([[500.,0.],[0.,0.]]),self.planes,"resolved",self.report)
        np.testing.assert_array_equal(outside,[True,False])
        for v in speeds.values():
            self.assertTrue(np.isnan(v[0]))
            self.assertEqual(v[1],0.)
