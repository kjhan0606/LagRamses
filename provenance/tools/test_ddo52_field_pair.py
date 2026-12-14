"""Analytic and synthetic checks of the paired field projection."""
import unittest

import numpy as np

from ddo52_field_pair import (M_PER_KPC, RINGS, SYSTEMIC_KMS, paired_signals, project,
                              streams, tracer, ring_inputs)


class FieldPairTest(unittest.TestCase):
    def test_harmonics_before_beam(self):
        phi = np.arange(64)*np.pi/32
        v = np.broadcast_to(30.+4*np.cos(2*phi)-6*np.sin(2*phi),(52,64))
        truth = ring_inputs(v,2.)
        np.testing.assert_allclose(truth["c1_kms"],32.)
        np.testing.assert_allclose(truth["c3_kms"],2.)
        np.testing.assert_allclose(truth["s3_kms"],-3.)
        np.testing.assert_allclose(truth["s1_kms"],2*np.minimum(np.arange(1,13)/4,1)-3.)
        np.testing.assert_allclose(truth["root_median_v2_kms"],30.)

    def test_pressure_gradient(self):
        h = 1e-5
        _, drift = tracer(RINGS,8,77,1.2)
        upper = tracer(RINGS*np.exp(h),8,77,1.2)[0]
        lower = tracer(RINGS*np.exp(-h),8,77,1.2)[0]
        np.testing.assert_allclose(drift,-64*np.log(upper/lower)/(2*h),rtol=1e-8)

    def test_projection(self):
        angle = np.array([0,np.pi,np.pi/2,-np.pi/2,2*np.pi-1e-12])
        los = project(np.full((52,64),40.),np.full(5,108.),angle,np.pi/2,3.)
        np.testing.assert_allclose(los-SYSTEMIC_KMS,[40,-40,3,-3,40],atol=1e-9)
        with self.assertRaises(ValueError):
            project(np.ones((52,64)),np.full(5,235.),angle,1.,0.)

    def test_sector_response(self):
        radii = RINGS/20
        field = (1600+100*np.cos(np.arange(64)*np.pi/32))/(radii[:,None]*M_PER_KPC/1e6)
        drift = np.full(52,100.)
        np.testing.assert_allclose(streams(radii,field,drift,0)**2,1500)
        v = streams(radii,field,drift,1)
        np.testing.assert_allclose(v[:,0]**2,1600)
        np.testing.assert_allclose(v[:,32]**2,1400)
        with self.assertRaises(ValueError):
            streams(radii,field,drift*20,1)

    def test_common_noise_and_sign(self):
        radii = RINGS/20
        base = np.full((52,64),1600.)/(radii[:,None]*M_PER_KPC/1e6)
        fields = dict(qumond=base.copy(), nfw_plus_baryons=base.copy(),local_vector=base.copy())
        v = SYSTEMIC_KMS+np.arange(45,-46,-1)*2.
        meta = dict(shape=(91,129,129),channel_velocity_km_s=v,beam_arcsec=[12,7],
                    beam_pa_deg=73,centre_zero_based=[64,64])
        noise = np.random.default_rng(15).normal(0,0.0005,meta['shape']).astype('f4')
        def run(response=1):
            return list(paired_signals(radii,fields,meta,np.diag([-5.,5.]),np.full_like(v,2),
                                       noise,response=response,radial_kms=0))
        from ddo52_field_pair import smooth_field
        a,b,local = run()
        fields["smooth_null"] = smooth_field(radii)
        original, _, _, null = run()
        np.testing.assert_array_equal(original[1],a[1])
        self.assertEqual(null[0],"smooth_null")
        self.assertAlmostEqual(null[2]["force_dex"]["full_ring"],0.)
        self.assertGreater(np.max(abs(null[1]-a[1])),1e-6)
        del fields["smooth_null"]
        np.testing.assert_array_equal(local[1],a[1])
        np.testing.assert_array_equal(a[1],b[1])
        fields['qumond'][RINGS==72] *= 1+0.1*np.cos(np.arange(64)*np.pi/32)
        c,d,_ = run()
        self.assertGreater(c[2]['force_dex']['positive_major_axis'],0)
        self.assertLess(c[2]['force_dex']['negative_major_axis'],0)
        self.assertEqual(c[2]['aperture_dex'], c[2]['projected_dex'])
        suppressed = run(0)[0][2]
        self.assertEqual(suppressed['force_dex'], c[2]['force_dex'])
        for side in ('positive_major_axis', 'negative_major_axis'):
            self.assertAlmostEqual(c[2]['response_dex'][side], c[2]['force_dex'][side])
            # Subtract the unperturbed curvature since pressure varies with radius.
            drift72 = tracer(np.array([72.]), 8., 77., 1.2)[1][0]
            sign = 1 if side == 'positive_major_axis' else -1
            # Median of the 11 samples at angles -5 through +5 times pi/32.
            bump = sign*160*np.cos(3*np.pi/32)
            expected = np.log10(1+bump/(1600-drift72))
            self.assertAlmostEqual(c[2]['streaming_dex'][side]-d[2]['streaming_dex'][side],
                                   expected)
            self.assertAlmostEqual(suppressed['response_dex'][side], 0.)
            self.assertAlmostEqual(suppressed['streaming_dex'][side],
                                   suppressed['streaming_dex']['full_ring'])
        np.testing.assert_array_equal(b[1],d[1])
        self.assertGreater(np.max(abs(c[1]-d[1])),1e-6)

    def test_projected_control(self):
        from ddo52_vector_response import local_projection, scalar_simple
        inward = np.array([0., 3., -3., 0.])*1e-12
        tangent = np.array([0., 4., 4., 5.])*1e-12
        expected = np.array([0., .6, -.6, 0.])*scalar_simple(5e-12)
        np.testing.assert_allclose(local_projection(inward,tangent),expected,atol=0)
        with self.assertRaises(ValueError):
            local_projection(inward,tangent[:2])
