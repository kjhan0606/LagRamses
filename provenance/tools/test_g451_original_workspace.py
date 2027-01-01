"""Exercise the original G451 workspace with archived decks and synthetic records."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py

from g451_rank_epoch import FIXED_EPOCHS, apply_workspace, verify_template, workspace
from g451_same import budget
from test_g451_rank_epoch import add_population, save

HERE = Path(__file__).resolve().parent


def deck(model):
    return (HERE.parent/'results'/'g451_z39_1804886'/f'{model}_control.nml').read_text()


class OriginalWorkspace(unittest.TestCase):
    def test_restore_and_reject_mutations(self):
        for model in ('l', 'q'):
            original = deck(model)
            verify_template(original, model)
            for route, (source, _, _) in FIXED_EPOCHS.items():
                with self.subTest(model=model, route=route):
                    caps = workspace(model, route)
                    self.assertEqual(bool(caps), source <= 29)
                    plan = dict(route=route, **caps)
                    changed = apply_workspace(original, model, plan)
                    self.assertEqual(apply_workspace(changed, model, plan, restore=True), original)
                    if caps:
                        for bad in [dict(plan, sink_capacity=2001), dict(plan, route='same39'),
                                    dict(route=route, particle_total=caps['particle_total'])]:
                            with self.assertRaises(AssertionError):
                                apply_workspace(changed, model, bad, restore=True)
                        for key in ('nsinkmax=2000', 'nparttot=67108864' if model=='q' else 'nparttot=256000000',
                                    'eps_star=0.01'):
                            self.assertIn(key, changed)
                            altered = changed.replace(key, key+'9')
                            with self.assertRaises(AssertionError):
                                verify_template(apply_workspace(altered, model, plan, restore=True), model)
                        with self.assertRaises(AssertionError):
                            verify_template(apply_workspace(changed, model, dict(route=route), restore=True), model)

    def test_charge_first_growth_once(self):
        main = dict(State='COMPLETED', ExitCode='0:0', AllocCPUS=64, ElapsedRaw=1000, JobIDRaw='502')
        table = {'502':main, '502.0':dict(main, NTasks=64, MaxRSS='4900000K')}
        with TemporaryDirectory() as tmp, patch('g451_same.series', return_value=[{}]), \
                patch('g451_same.project', return_value=dict(below_limits=True)):
            d = Path(tmp)
            save(d/'policy.json', dict(route='qfirst39'))
            before = budget(d,'q',5,table,'502',1/30)
            first = budget(d,'q',6,table,'502',1/25)
            save(d/'policy.json', dict(route='same29', **workspace('q','same29')))
            after = budget(d,'q',7,table,'502',1/20)
            self.assertTrue(before['fits'] and after['fits'])
            self.assertFalse(first['fits'])
            self.assertEqual(first['workspace_gib_per_rank'], (1992*8192 + 983040*256)/2**30)
            self.assertEqual(after['workspace_gib_per_rank'], 0.)

    def test_read_parent_and_child_limits_separately(self):
        # A tiny test of the command used after a same-layout QUMOND restart.
        with TemporaryDirectory() as tmp:
            history = []
            for number, route in [(6, 'qfirst39'), (7, 'same29'), (8, 'same24')]:
                run = Path(tmp)/str(number)
                out = run/f'output_{number:05d}'
                out.mkdir(parents=True)
                (out/'COMPLETE').write_text(f'{number:05d}\n')
                policy = dict(model='q', route=route, **workspace('q', route))
                save(run/'policy.json', policy)
                (run/'effective.nml').write_text(apply_workspace(deck('q'),'q',policy))
                a = 1/(60-5*number)
                step = number*100
                save(run/'summary.json', dict(aexp=a, step=step))
                with h5py.File(out/f'data_{number:05d}.h5','x') as f:
                    f.create_group('header').attrs.update(ncpu=2, nstep_coarse=step, aexp=a)
                    f.create_group('sinks')
                    f.create_group('particles')['npart_per_cpu'] = [0,0]
                checkpoint = add_population(run,'q',number,number-6)
                (run/'rank_0.log').write_text('')
                (run/'rank_1.log').write_text(
                    f'RAR_STELLAR_BIRTH_V1 {step-100} 20 1 {number-5} -1 1 3e-9 1 1 0 0 0 0\n')
                if history:
                    parent, old = history[-1]
                    cmd = [sys.executable, '-sB', HERE/'g451_population.py', 'q', old, checkpoint, '2', parent]
                    result = json.loads(subprocess.check_output(cmd, cwd=run))
                    self.assertEqual(result['after']['sink_ids'], list(range(1,10)))
                    self.assertEqual(result['preserved_stars'], number-6)
                    self.assertEqual(result['new_stars'], 1)
                    if number == 8:
                        save(parent/'policy.json', dict(model='q',route='same29'))
                        failure = subprocess.run(cmd, cwd=run, capture_output=True)
                        self.assertNotEqual(failure.returncode, 0)
                        self.assertIn(b'black hole counters', failure.stderr)
                history.append((run, checkpoint))


if __name__ == '__main__':
    unittest.main()
