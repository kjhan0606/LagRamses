"""Synthetic round trip through the paired full-ring estimator."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from ddo52_field_pair import ring_inputs, RINGS
from ddo52_field_recovery import MODELS, RADII, curvature, evaluate, tracer


class RecoveryTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        density, drift = tracer(RADII,8,77,1.2)
        for model in MODELS:
            folder = self.root/model
            fit = folder/'fit'
            fit.mkdir(parents=True)
            speed = np.full(12,40.)
            if model == 'qumond':
                speed[RADII == 72] = 38
            inputs = np.full((len(RINGS),64),40.)
            inputs[np.isin(RINGS,RADII)] = speed[:,None]
            truth = dict(ring_inputs=ring_inputs(inputs,0),model=model,seed=20,noise_sha256='a'*64,response=0,radial_kms=0,
                         weighting='natural',cutoff_arcsec=234,sigma_kms=8,scale_arcsec=77,
                         core=1.2,angles_deg=[55.1,6.5],
                         streaming_dex=dict(full_ring=curvature(speed**2)),
                         force_dex=dict(full_ring=curvature(speed**2+drift)))
            (folder/'cube_input.json').write_text(json.dumps(dict(injection=truth)))
            (folder/'natural.par').write_text(
                f'FITSFILE {folder}/natural_crop.fits\nOUTFOLDER {fit}\nTWOSTAGE false\n')
            self.rings = fit/'rings_final1.txt'
            self.rings.write_text(''.join(f'0 {r} {v} 8 55.1 6.5\n' for r,v in zip(RADII,speed)))
            self.profile = fit/'densprof.txt'
            self.profile.write_text(''.join(f'{r} 0 0 0 0 0 0 0 0 {d}\n' for r,d in zip(RADII,density)))

        self.rings = self.root/'nfw_plus_baryons/fit/rings_final1.txt'
        self.profile = self.root/'nfw_plus_baryons/fit/densprof.txt'

    def test_null_round_trip(self):
        from ddo52_field_pair import smooth_field, streams
        from ddo52_field_recovery import scan
        import shutil
        folder = self.root/"smooth_null"
        shutil.copytree(self.root/"local_vector", folder)
        params = folder/"natural.par"
        params.write_text(params.read_text().replace("local_vector","smooth_null"))
        radii = RINGS/20
        _, drift = tracer(RINGS,8,77,1.2)
        v = streams(radii,smooth_field(radii),drift,1)
        speed = v[np.isin(RINGS,RADII),0]
        info = folder/"cube_input.json"
        record = json.loads(info.read_text())
        record["injection"].update(model="smooth_null",ring_inputs=ring_inputs(v,0),
                                   streaming_dex=dict(full_ring=curvature(speed**2)),
                                   force_dex=dict(full_ring=0.))
        info.write_text(json.dumps(record))
        (folder/"fit/rings_final1.txt").write_text(
            "".join(f"0 {r} {u} 8 55.1 6.5\n" for r,u in zip(RADII,speed)))
        result = evaluate(self.root)["models"]["smooth_null"]
        self.assertEqual(len(result["null_scan"]),6)
        np.testing.assert_allclose([x["dex"] for x in result["null_scan"]],0,atol=1e-7)
        self.assertEqual(scan(RADII)[3]["arcsec"],[36,72,108])

    def test_scan_recovers_injected_depression(self):
        from ddo52_discrimination import evaluate as score
        train = evaluate(self.root)
        test = evaluate(self.root)
        test["common"].update(seed=21,noise_sha256="b"*64)
        report = score([train],[test])["feature_recovery"]
        q = report["individual"]["qumond"]
        self.assertEqual(q["target_window"],[36,72,108])
        self.assertLess(q["injected_dex"][3],0)
        self.assertLess(q["fixed_rmse_dex"],1e-7)
        self.assertEqual(q["match_fraction"],1.)
        self.assertEqual(report["paired_qumond_minus"]["local_vector"]["match_fraction"],1.)

    def test_exact(self):
        result = evaluate(self.root)
        json.dumps(result,allow_nan=False)
        for model in result['models'].values():
            for key in ('fit_minus_c1_kms','fit_minus_reference_kms','dispersion_error_kms'):
                np.testing.assert_allclose(model[key],0.,atol=1.e-12)
        self.assertFalse(result['local_control']['transfer_warning'])
        self.assertFalse(result['transfer_warning'])
        self.assertAlmostEqual(result['qumond_minus_nfw']['refit_dex'],2*np.log10(38/40))
        for key in ('fit_shift_dex','pressure_estimator_shift_dex','net_shift_dex'):
            self.assertAlmostEqual(result[key],0,places=7)

    def test_missing_density(self):
        self.profile.write_text('1 2\n')
        result = evaluate(self.root)
        self.assertIsNone(result['net_shift_dex'])
        self.assertIsNotNone(result['qumond_minus_nfw']['known_pressure_dex'])

    def test_incomplete(self):
        self.rings.write_text(''.join(self.rings.read_text().splitlines(True)[:-1]))
        result = evaluate(self.root)
        self.assertIsNone(result['fit_shift_dex'])
        self.assertIsNone(result['models'][MODELS[1]]['dispersion_error_kms'][-1])
        self.assertAlmostEqual(result['models'][MODELS[1]]['fit_minus_c1_kms'][0],0.)
        self.assertEqual(result['models'][MODELS[1]]['missing_arcsec'],[108.])

    def test_unmatched_noise(self):
        path = self.root/MODELS[0]/'cube_input.json'
        path.write_text(path.read_text().replace('a'*64,'b'*64))
        with self.assertRaises(ValueError):
            evaluate(self.root)

    def test_control_failure_is_isolated(self):
        path = self.root/'local_vector/fit/rings_final1.txt'
        path.write_text(''.join(path.read_text().splitlines(True)[:-1]))
        result = evaluate(self.root)
        self.assertIsNone(result['local_control']['transfer_warning'])
        self.assertFalse(result['transfer_warning'])

    def test_warning_on_reversal(self):
        path = self.root/'local_vector/fit/rings_final1.txt'
        path.write_text(path.read_text().replace('72.0 40.0','72.0 34.0'))
        result = evaluate(self.root)
        self.assertTrue(result['local_control']['transfer_warning'])
        self.assertFalse(result['transfer_warning'])

    def test_velocity_errors_change_under_pressure_correction(self):
        self.rings.write_text(self.rings.read_text().replace('72.0 40.0','72.0 32.0'))
        report = evaluate(self.root)
        parts = report['net_components']
        self.assertGreater(abs(report['pressure_reweighting_dex']),1e-5)
        self.assertAlmostEqual(parts['velocity_with_known_pressure_dex'],
                               report['fit_shift_dex']+report['pressure_reweighting_dex'])
        self.assertAlmostEqual(sum(parts.values()), report['net_shift_dex'])
        self.assertAlmostEqual(report['local_control']['net_shift_dex'],0,places=7)

    def test_pressure_sources(self):
        for sigma, scale in [(12,77),(8,35),(12,35)]:
            with self.subTest(sigma=sigma, scale=scale):
                density, drift = tracer(RADII,sigma,scale,1.2)
                self.profile.write_text(''.join(f'{r} 0 0 0 0 0 0 0 0 {d}\n' for r,d in zip(RADII,density)))
                self.rings.write_text(''.join(f'0 {r} 40 {sigma} 55.1 6.5\n' for r in RADII))
                report = evaluate(self.root)
                parts = report['net_components']
                self.assertAlmostEqual(parts['velocity_with_known_pressure_dex'],0)
                self.assertAlmostEqual(sum(parts.values()),report['net_shift_dex'])
                self.assertAlmostEqual(report['net_shift_dex'],
                                       curvature(40**2+tracer(RADII,8,77,1.2)[1])-curvature(40**2+drift),
                                       places=7)
                self.assertEqual(abs(parts['dispersion_shift_dex'])>1e-7,sigma!=8)
                self.assertEqual(abs(parts['density_slope_shift_dex'])>1e-7,scale!=77)

    def test_pressure_failure_preserves_velocity_component(self):
        self.profile.unlink()
        parts = evaluate(self.root)['net_components']
        self.assertAlmostEqual(parts['velocity_with_known_pressure_dex'],0)
        self.assertIsNone(parts['dispersion_shift_dex'])
        self.assertIsNone(parts['density_slope_shift_dex'])
