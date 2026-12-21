"""Regression for the text/template entry point retained when merging main."""
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'patch' / 'cuRamses' / 'aux'))
import ramses_nml_generator as rng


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
