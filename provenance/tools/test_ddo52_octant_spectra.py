import unittest
from unittest.mock import patch
import numpy as np
from ddo52_field_pair import RINGS, M_PER_KPC, SYSTEMIC_KMS, paired_signals
from ddo52_octant_noise import pixels
from ddo52_octant_spectra import spectra, compare, amplitudes


class Matched(unittest.TestCase):
    def setUp(self):
        self.r = RINGS/20
        base = np.full((52,64),1600.)/(self.r[:,None]*M_PER_KPC/1e6)
        self.fields = dict(qumond=base*(1+.15*np.cos(3*np.arange(64)*np.pi/32)),
                           nfw_plus_baryons=base,local_vector=base)
        self.v = SYSTEMIC_KMS+np.arange(45,-46,-1)*2.
        self.widths = np.full_like(self.v,2.)
        self.meta = dict(shape=(91,129,129),channel_velocity_km_s=self.v,beam_arcsec=[12,7],
                         beam_pa_deg=73,centre_zero_based=[64,64])
        self.matrix = np.diag([-5.,5.])
        phi = np.tile(np.arange(8)*np.pi/4,3)
        xy = np.column_stack([np.sin(phi),np.cos(phi)])*np.repeat([6.,12.,18.],8)[:,None]
        self.sample = pixels(xy+[64.3,64.7],(129,129))

    def test_matches_full_cube_at_fractional_pixels(self):
        args = self.meta,self.matrix,self.sample,self.v,self.widths
        small = dict(spectra(*args,self.r,self.fields,1.))
        y,x,w = self.sample
        for key,cube,_ in paired_signals(self.r,self.fields,self.meta,self.matrix,self.widths,
                                         np.zeros(self.meta["shape"]),response=1.,radial_kms=0.):
            np.testing.assert_allclose(small[key],np.einsum("cia,ia->ic",cube[:,y,x],w),
                                       atol=1.e-10,rtol=1.e-6)

    def test_support_and_covariance(self):
        noise = [dict(halfwidth_kms=16.,status="insufficient_flux"),
                 dict(halfwidth_kms=24.,status="ok",ring_covariance_kms2=4*np.eye(3))]
        with patch("ddo52_octant_spectra.load_fields",return_value=(self.r,self.fields)):
            rows = compare(self.meta,self.matrix,self.sample,self.v,self.widths,
                           np.full(24,SYSTEMIC_KMS),noise)
        self.assertEqual(len(rows),8)
        for row in rows:
            if row["support"]=="ok":
                self.assertAlmostEqual(row["noise_only_ring_distance"],np.linalg.norm(row["window_gap_kms"])/2)
            else:
                self.assertNotIn("noise_only_ring_distance",row)
            if not row["response"]:
                np.testing.assert_allclose(row["window_gap_kms"],0.,atol=1.e-11)

    def test_narrow_window_attenuates_alternating_lines(self):
        centres = np.full(24,SYSTEMIC_KMS)
        v0 = centres+np.tile((-1.)**np.arange(8),3)*10
        lines = np.exp(-.5*((self.v-v0[:,None])/8.)**2)
        full,cut,fraction = amplitudes(lines,self.v,self.widths,centres,16.)
        np.testing.assert_allclose(full,10.)
        self.assertTrue(np.all((cut>0)&(cut<full)))
        self.assertLess(fraction,1.)

    def test_signed_paired_residuals_and_abstention(self):
        import json
        from ddo52_octant_noise import centroid_noise, window_shift
        from ddo52_octant_spectra import observed_residuals
        centres = np.full(24,SYSTEMIC_KMS)
        peaks = centres+np.repeat([3.,-8.,6.],8)*np.tile((-1.)**np.arange(8),3)
        signal = 20*np.exp(-.5*((self.v-peaks[:,None])/8)**2)
        spatial = np.eye(24)
        spectral = np.eye(len(self.v))
        def run(data):
            observations,rows = [],[]
            for h in (16.,24.):
                observations.append(centroid_noise(data,self.v,self.widths,centres,h,
                                                    spatial,spectral,details=True))
                expected = amplitudes(signal,self.v,self.widths,centres,h)[1]
                rows.append(dict(response=1.,halfwidth_kms=h,window_predictions_kms=dict(
                    qumond=expected,nfw_plus_baryons=expected+[0.,h/8,0.])))
            shift = window_shift(*observations,spatial,spectral)
            report = observed_residuals(rows,observations,shift)
            json.dumps(report,allow_nan=False)
            return report["models"]
        q,n = run(signal)
        for row in q["windows"]:
            np.testing.assert_allclose(row["residual_kms"],0.,atol=1e-12)
        self.assertAlmostEqual(q["bend_residual_change_kms"],0.)
        self.assertAlmostEqual(n["bend_residual_change_kms"],-1.)
        partial = signal.copy()
        partial[0] = 0.
        q,n = run(partial)
        self.assertIsNone(n["residual_change_kms"][0])
        self.assertNotIn("bend_residual_change_kms",q)
        self.assertNotIn("noise_only_residual_norm",q["windows"][0])
