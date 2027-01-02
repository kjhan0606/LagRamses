"""Exercise one guarded-to-capture transition and a later same-mode restart."""
from contextlib import chdir
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py

import g451_rank_epoch as epoch

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / 'results'
TRIAL = RESULTS / 'g451_q29_capture_1924588'


def write(directory, name, value):
    (directory / name).write_text(json.dumps(value))


def snapshot(run, number, step, z, mode):
    folder = run / f'output_{number:05d}'
    folder.mkdir(parents=True)
    (folder / 'COMPLETE').write_text(f'{number:05d}')
    path = folder / f'data_{number:05d}.h5'
    with h5py.File(path, 'x') as f:
        f.create_group('header').attrs.update(ncpu=64, nstep_coarse=step, aexp=1/(z+1),
            levelmin=8, nlevelmax=20, qumond_sync_schema=2, qumond_source_generation=step,
            qumond_source_mode=mode, qumond_previous_step=step-1, qumond_force_enabled=1, ngrid_current=2)
        f['amr/level_8/ngrid_per_cpu'] = [2]+[1]*63
        f.create_group('particles').attrs['npart_total'] = 0
        f.create_group('sinks').attrs['nsink'] = 0
    write(run, 'summary.json', dict(model='q', step=step, aexp=1/(z+1), particles=0, sinks=0,
                                    checkpoint_bytes=path.stat().st_size))
    return path


class CaptureRelease(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.trial = self.root / 'trial'
        (self.trial/'claimed').mkdir(parents=True)
        for name in ('inputs.sha256', 'parents.sha256'):
            shutil.copyfile(TRIAL/name, self.trial/name)
        (self.trial/'claimed/id').write_text('1924588')
        for name in ('comparison.json', 'checkpoint.json'):
            write(self.trial, name, {})
        (self.trial/'COMPLETE').write_text('G451_Q29_CAPTURE_RESTART_VERIFIED')
        self.enterContext(patch.object(epoch, 'CAPTURE_TRIAL', self.trial))
        self.pin()

    def pin(self):
        manifest = self.trial/'artifacts.sha256'
        manifest.write_text(''.join(epoch.digest(self.trial/f)+'  '+f+'\n' for f in
            ('claimed/id','inputs.sha256','parents.sha256','comparison.json','checkpoint.json')))
        self.release = (29, epoch.digest(manifest))
        self.enterContext(patch.object(epoch, 'CAPTURE_RELEASE', self.release))

    def test_not_implicit(self):
        self.assertEqual(epoch.capture_policy('q', 'qfirst39'), {})
        self.assertEqual(epoch.capture_policy('l', 'same29'), {})
        with patch.object(epoch, 'CAPTURE_RELEASE', None):
            self.assertEqual(epoch.capture_policy('q', 'same29'), {})
        with patch.object(epoch, 'CAPTURE_RELEASE', (39, 'a'*64)):
            with self.assertRaises(ValueError):
                epoch.capture_policy('q', 'same39')

    def test_altered_receipts(self):
        policy = epoch.capture_policy('q', 'same29')
        with self.assertRaisesRegex(ValueError, 'Unverified'):
            epoch.verified_reader(dict(policy, artifacts_sha256='a'*64))
        write(self.trial, 'comparison.json', {'changed': True})
        with self.assertRaisesRegex(ValueError, 'Changed capture evidence'):
            epoch.verified_reader(policy)

    def test_two_intervals(self):
        # No live inputs or executable. Test the archived deck with miniature headers.
        reader = self.root/'reader'
        reader.write_text('fixture')
        self.enterContext(patch.object(epoch, 'CAPTURE_READER', reader))
        self.enterContext(patch.object(epoch, 'CAPTURE_BINARY', epoch.digest(reader)))
        parents = self.trial/'parents.sha256'
        parents.write_text(epoch.digest(reader)+'  '+str(reader)+'\n')
        self.enterContext(patch.object(epoch, 'CAPTURE_PARENTS', epoch.digest(parents)))
        self.pin()
        self.enterContext(patch.object(epoch, 'check_writer', side_effect=lambda f, m, n:
            dict(step=int(f['header'].attrs['nstep_coarse']), writer=n)))
        parent = self.root/'g451_z29_q_1913546'
        snapshot(parent, 6, 959, 29, 127)
        shutil.copyfile(RESULTS/'g451_z29_q_1913546/policy.json', parent/'policy.json')
        shutil.copyfile(RESULTS/'g451_q29_advance_1913546/effective.nml', parent/'effective.nml')
        for n, z, end in ((6, 29, 24), (7, 24, 19)):
            run = self.root/f'g451_z{end}_q_501'
            peer = self.root/f'g451_z{z}_l_502'
            run.mkdir()
            peer.mkdir()
            old_step = 959+(n-6)*100
            partner = dict(aexp=1/(z+1), step=old_step+20, checkpoint_bytes=4096)
            write(peer, 'summary.json', partner)
            write(peer, 'policy.json', dict(output_number=n))
            shutil.copyfile(HERE/'zoom_hydro_runtime.sh', run/'zoom_hydro_runtime.sh')
            def inventory(p, m, no, state, route):
                return dict(aexp=state['aexp'], step=state['step'], ranks=epoch.LAYOUT[m][3])
            with chdir(run), patch.object(epoch, 'same_parent', side_effect=inventory):
                policy = epoch.prepare('q', parent, partner, n, 64, self.root, f'same{z}', peer=peer)
            self.assertEqual(policy['capture']['input_mode'], 127 if n == 6 else 255)
            self.assertEqual(policy['capture']['output_mode'], 255)
            write(run, 'policy.json', policy)
            write(run, 'overlap.json', dict(model='q', step=old_step, writer_ranks=64,
                                            reader_ranks=64, saved_aexp=1/(z+1)))
            path = snapshot(run, n+1, old_step+100, end, 255)
            marker = f'RAR_QUMOND_CAPTURE_RESTART_V1 {old_step} 127 255\n'
            log = run/'rank_0.log'
            log.write_text('' if n == 6 else marker)
            with self.assertRaisesRegex(ValueError, 'transition'):
                epoch.verify_output(run, 'q')
            log.write_text(marker if n == 6 else '')
            self.assertEqual(epoch.verify_output(run, 'q'), path)
            with h5py.File(path, 'r+') as f:
                f['header'].attrs.modify('qumond_source_mode', 127)
            with self.assertRaises(AssertionError):
                epoch.verify_output(run, 'q')
            with h5py.File(path, 'r+') as f:
                f['header'].attrs.modify('qumond_source_mode', 255)
            parent = run
        reader.write_text('modified')
        with self.assertRaisesRegex(ValueError, 'Different capture test or reader'):
            epoch.verified_reader(policy['capture'])
