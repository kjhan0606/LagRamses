"""Regression for the text/template entry point retained when merging main."""
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import mkrun
import ramses_nml_generator as rng
from ramses_run_gui import ReplayUI


class MainMergeTest(unittest.TestCase):
    def run_generator(self, *args):
        return subprocess.run([sys.executable, str(ROOT / 'mkrun.py'), *args],
                              cwd=ROOT, text=True, capture_output=True, check=True)

    def test_adaptive_balance_explicit_settings(self):
        with tempfile.TemporaryDirectory() as tmp:
            for order in ('hilbert', 'ksection'):
                out = Path(tmp) / order
                self.run_generator('--mode', 'text', '--outdir', str(out),
                                   '--name', order, '--ic', 'none',
                                   '--adaptive-balance', order)
                vals, _ = rng.parse_namelist((out / (order + '.nml')).read_text())
                self.assertEqual(vals['ordering'].strip("'\""), order)
                self.assertEqual(vals['memory_balance'].lower(), '.false.')
                self.assertEqual(vals['cost_weighting'].lower(), '.true.')
                self.assertEqual(int(vals['nremap']), 0)
                self.assertEqual(int(vals['lb_timing_interval']), 1)
                self.assertAlmostEqual(float(vals['time_balance_alpha']), 0.3)
                self.assertAlmostEqual(float(vals['lb_timing_ema_alpha']), 0.25)
                self.assertAlmostEqual(float(vals['remap_thresh']), 0.05)

    def test_template_preserves_schedule_and_explicit_override(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            self.run_generator('--mode', 'text', '--outdir', str(tmp / 'base'),
                               '--name', 'base', '--ic', 'none', '--boxlen', '50',
                               '--set', 'courant_factor=0.7', '--redshifts', '1,0')
            base = tmp / 'base' / 'base.nml'
            self.run_generator('--mode', 'text', '--outdir', str(tmp / 'derived'),
                               '--name', 'derived', '--ic', 'none', '--template',
                               str(base), '--set', 'courant_factor=0.6')
            original, _ = rng.parse_namelist(base.read_text())
            derived, _ = rng.parse_namelist((tmp / 'derived' / 'derived.nml').read_text())
            self.assertEqual(original['noutput'], '2')
            self.assertEqual(derived['noutput'], '2')
            self.assertEqual(derived['aout'], original['aout'])
            self.assertEqual(float(derived['boxlen']), 50.0)
            self.assertEqual(float(derived['courant_factor']), 0.6)

    def test_sidm_macro_text_is_opt_in_and_grouped(self):
        with tempfile.TemporaryDirectory() as tmp:
            common = ('--mode', 'text', '--outdir', tmp, '--ic', 'none')
            self.run_generator(*common, '--name', 'cdm')
            self.run_generator(*common, '--name', 'macro', '--dm', 'sidm',
                               '--set', 'sidm_type=yukawa_born', '--set', 'sidm_v0=75.5',
                               '--set', 'sidm_angular=isotropic', '--set', 'sidm_macro_eff=.true.',
                               '--set', 'sidm_macro_nmin=48')
            base, groups = rng.parse_namelist((Path(tmp) / 'cdm.nml').read_text())
            self.assertNotIn('sidm', base)
            self.assertNotIn('SIDM_PARAMS', groups)
            text = (Path(tmp) / 'macro.nml').read_text()
            self.assertEqual(text.count('&SIDM_PARAMS'), 1)
            self.assertIn('sidm=.true.', text.split('&RUN_PARAMS\n')[1].split('\n/')[0])
            block = text.split('&SIDM_PARAMS\n')[1].split('\n/')[0].splitlines()
            self.assertCountEqual(block, ['sidm_cross_section=1.', "sidm_type='yukawa_born'",
                                          'sidm_v0=75.5', "sidm_angular='isotropic'",
                                          'sidm_macro_eff=.true.', 'sidm_macro_nmin=48'])

    def test_sidm_macro_rejects_fractional_threshold_before_writing(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(subprocess.CalledProcessError) as error:
                self.run_generator('--mode', 'text', '--outdir', tmp, '--name', 'bad', '--ic', 'none',
                                   '--dm', 'sidm', '--set', 'sidm_macro_eff=.true.',
                                   '--set', 'sidm_macro_nmin=3.5')
            self.assertIn('sidm_macro_nmin', error.exception.stderr)
            self.assertFalse((Path(tmp) / 'bad.nml').exists())

    def test_sidm_born_wizard_selects_matching_angles(self):
        for macro, angle in ((False, 'yukawa'), (True, 'isotropic')):
            values = {'pic': True}
            ui = ReplayUI(['sidm', 1.0, 'yukawa_born', macro, 100.0] + ([32] if macro else []))
            mkrun.collect_dm_sector(values, ui)
            self.assertEqual(values['sidm_angular'], angle)
            self.assertEqual(values.get('sidm_macro_eff', False), macro)
            self.assertEqual('sidm_macro_nmin' in values, macro)
            self.assertFalse([m for m in rng.validate_params(values) if m.level == 'ERROR'])

    def test_sidm_explicit_values_and_fixed_profile_parameters(self):
        text = rng.format_namelist(dict(pic=True, sidm=True, sidm_type='power_law',
                                        sidm_power=0.0, sidm_npart_min=3, poisson=True,
                                        gravity_type=-5, gravity_params='1, 1, 2, 3'))
        raw, _ = rng.parse_namelist(text)
        self.assertEqual(float(raw['sidm_power']), 0.0)
        self.assertEqual(int(raw['sidm_npart_min']), 3)
        self.assertEqual(int(raw['gravity_type']), -5)
        self.assertEqual([float(x) for x in raw['gravity_params'].split(',')], [1, 1, 2, 3])

    def test_sidm_rejects_incompatible_models(self):
        for override in (dict(sidm_macro_eff=False), dict(sidm_angular='yukawa'),
                         dict(sidm_type='yukawa'), dict(sidm_v0=0), dict(sidm_macro_nmin=1)):
            with self.subTest(override=override):
                values = dict(pic=True, sidm=True, sidm_type='yukawa_born', sidm_macro_eff=True)
                values.update(override)
                with self.assertRaisesRegex(ValueError, 'sidm_'):
                    rng.format_namelist(values)

    def test_ccsn_remnant_option_uses_one_stellar_group_and_is_opt_in(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            common = ('--mode', 'text', '--run-mode', 'hydro', '--physics', 'on',
                      '--ic', 'none', '--outdir', str(tmp))
            self.run_generator(*common, '--name', 'base')
            self.run_generator(*common, '--name', 'ccsn',
                               '--set', 'feedback_mode=channel_resolved',
                               '--set', 'fate_policy=user_selected_model_v1',
                               '--set', 'high_mass_history_path=mixed-v5.nml',
                               '--set', 'yield_source_basis=per_star_cumulative',
                               '--set', 'outformat=hdf5',
                               '--set', 'use_ccsn_remnant=.true.')
            base = (tmp / 'base.nml').read_text()
            selected = (tmp / 'ccsn.nml').read_text()
            self.assertNotIn('use_ccsn_remnant', base)
            self.assertEqual(selected.count('&STELLAR_ENRICHMENT_PARAMS'), 1)
            values, _ = rng.parse_namelist(selected)
            self.assertEqual(values['use_ccsn_remnant'], '.true.')
            self.assertEqual(values['feedback_mode'], "'channel_resolved'")

    def test_ccsn_remnant_rejects_incompatible_feedback(self):
        values = dict(hydro=True, metal=True, feedback_mode='legacy',
                      delayed_cooling=True, use_ccsn_remnant=True)
        messages = rng.validate_params(values)
        self.assertTrue(any(msg.level == 'ERROR' and 'use_ccsn_remnant' in str(msg)
                            for msg in messages))

    def test_text_help_is_reachable_without_interaction(self):
        result = self.run_generator('--mode', 'text', '--help')
        self.assertIn('--template', result.stdout)
        self.assertIn('--set', result.stdout)


if __name__ == '__main__':
    unittest.main()
