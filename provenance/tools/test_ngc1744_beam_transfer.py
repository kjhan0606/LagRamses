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

    def test_common_flow_cancels_only_in_linear_gap(self):
        from ngc1744_streaming import Streaming
        points = np.mgrid[-240:241:5,-150:151:5].reshape(2,-1).T
        x,y = points.T
        flux = 1.+12.*np.exp(-((x-85.)**2+(y-15.)**2)/250.)
        def rows(v):
            return list(transfer(points,flux,self.planes,"resolved",self.report,np.diag([100.,180.]),
                                 Streaming(8.,v,lambda r:-.01*r**2)))
        plus, minus = rows(5.), rows(-5.)
        for a,b in zip(plus,minus,strict=True):
            self.assertAlmostEqual(a["smoothed_gap_los_kms"],b["smoothed_gap_los_kms"],delta=1e-10)
        self.assertGreater(max(abs(a["smoothed_gap_accel_m_s2"]-b["smoothed_gap_accel_m_s2"])
                               for a,b in zip(plus,minus)),1e-18)

    def test_baseline_keeps_invalid_pressure_rows(self):
        from ngc1744_beam_transfer import compare_baseline
        row = dict(morphology="resolved",control="nfw",middle_kpc=1.,sigma_kms=0.,radial_kms=0.)
        for metric in ("accel_m_s2","centered_accel_m_s2","los_kms"):
            for field in ("qumond_smoothed","control_smoothed","smoothed_gap"):
                row[field+"_"+metric] = 1.
        perturbed = dict(row,sigma_kms=8.,smoothed_gap_los_kms=None,qumond_smoothed_accel_m_s2=3.)
        compare_baseline([perturbed,row])
        self.assertIsNone(perturbed["change_from_cold_smoothed_gap_los_kms"])
        self.assertEqual(perturbed["change_from_cold_qumond_smoothed_accel_m_s2"],2.)

    def test_common_systemic_velocity_with_arbitrary_radial_halo(self):
        from ngc1744_beam_transfer import systemic_null, PROJECTION
        rng = np.random.default_rng(1744)
        g = rng.uniform(1.e-11,3.e-11,(2,len(RADII),11))
        for halo in (0.,rng.uniform(0.,1.e-10,(len(RADII),1))):
            u = np.sqrt((g+halo)*RADII[:,None]*M_PER_KPC/1.e6)*PROJECTION
            u[1] *= -1
            np.testing.assert_allclose(list(systemic_null(u+900,g)),[[900.,0.]]*9,atol=1.e-11)
            u[0,6,0] += 3.
            original = np.array(list(systemic_null(u,g)))
            shifted = np.array(list(systemic_null(u+900,g)))
            np.testing.assert_allclose(shifted-original,[[900.,0.]]*9,atol=1.e-11)
            self.assertGreater(original[4,1],.01)
            u[0,6,0] = np.nan
            self.assertEqual(list(systemic_null(u,g)).count((None,None)),3)
        self.assertEqual(list(systemic_null(np.zeros_like(g),g)),[(None,None)]*9)

    def test_null_in_transfer(self):
        points = np.mgrid[-240:241:5,-150:151:5].reshape(2,-1).T
        self.planes["resolved_newton"][0] += 1.e-11
        bounds = []
        result = list(transfer(points,np.ones(len(points)),self.planes,"resolved",
                               self.report,np.diag([100.,180.]),halo_bounds=bounds))
        self.assertEqual(len(bounds[0]["cases"]),6)
        direct = {row["model"]:row for row in bounds[0]["cases"] if row["sampling"]=="direct"}
        self.assertLessEqual(direct["nfw"]["upper_kms"],.001)
        self.assertLess(bounds[0]["forward_cold_halo"]["nfw"]["upper_kms"],1.e-8)
        self.assertGreater(direct["qumond"]["lower_kms"],.01)
        nfw = [r for r in result if r["control"]=="nfw"]
        self.assertEqual(len(nfw),9)
        for row in nfw:
            self.assertLess(row["control_direct_null_residual_kms"],1.e-10)
        self.assertGreater(max(r["qumond_direct_null_residual_kms"] for r in nfw),.01)

    def test_empirical_beam(self):
        from ngc1744_beam_transfer import apertures, empirical_beam
        targets = apertures()
        points = targets.reshape(-1,2)
        g = np.full(targets.shape[:-1],1.e-11)
        flux = np.ones(len(points))
        def run(cov):
            return list(empirical_beam(points,flux,targets,cov,g.ravel(),g))
        flux[6*11+5] = 500.
        rows = run(np.eye(2)*100.)
        self.assertTrue(all(abs(r["empirical_direct_los_kms"])<1.e-12 for r in rows))
        self.assertGreater(max(abs(r["empirical_smoothed_los_kms"]) for r in rows),.01)
        g[0,6,5] = -1.e-11
        rows = run(np.eye(2)*.0001)
        self.assertEqual(sum(r["empirical_smoothed_los_kms"] is None for r in rows),3)
        self.assertEqual(rows[4]["empirical_max_unusable_flux_fraction"],1.)
