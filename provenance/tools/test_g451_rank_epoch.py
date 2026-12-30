"""Test both restart boundaries with example metadata and archived stellar tables."""
from contextlib import chdir
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import h5py
import numpy as np

from g451_birth_conditions import check_binary
from g451_rank_epoch import prepare as stage, verify_output
from g451_writer import RANK, SOURCE, WriterMismatch
from zoom_resume import prepare


ROOT = Path(__file__).resolve().parent
BUILDS = Path('/gpfs/kjhan/RAR_QUMOND/builds')


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


def mock_output(root, number, model, step, expansion, writer=None):
    """Use the archived stellar array with a small test mesh and no gas fields."""
    parent = root/f'output_{number:05d}'
    parent.mkdir()
    path = parent/f'data_{number:05d}.h5'
    n = 51043042 if model == 'l' else 0
    writer = writer or (8 if n else 16)
    key = ('corrected' if writer == 32 else 'native_l') if n else 'native_q'
    row = json.loads((ROOT/'writers.json').read_text())[key]
    with h5py.File(row['path'], 'r') as src:
        values = src[SOURCE][:]
        assert hashlib.sha256(values).hexdigest() == row['source_sha256']
    with h5py.File(path, 'x') as f:
        h = f.create_group('header')
        h.attrs.update(dict(ncpu=writer, nstep_coarse=step, levelmin=8, nlevelmax=20,
                            aexp=expansion, qumond_source_generation=step, qumond_source_mode=127))
        for part in ('', '_middle', '_low'):
            f['domain/bound_key'+part] = np.zeros(writer+1)
        level = f.create_group('amr/level_1')
        level.attrs['ngrid_total'] = 1
        level['ngrid_per_cpu'] = [1]+[0]*(writer-1)
        f.create_group('particles').attrs.update(dict(npart_total=n, stellar_source_model_enabled=1))
        f['particles/npart_per_cpu'] = [n]+[0]*(writer-1)
        f[SOURCE] = values
        f.create_group('sinks').attrs.update(dict(nsink=0, nindsink=0))
    (parent/'COMPLETE').write_text(f'{number:05d}\n')
    save(root/'summary.json', dict(model=model, aexp=expansion, step=step,
         checkpoint_bytes=path.stat().st_size, particles=n, active_stars=0,
         cumulative_births=0, sinks=0, nonzero_particle_epochs=0))


def exercise(model, split):
    label = model+('_split' if split else '_direct')
    ranks = 32 if model == 'l' else 64
    rejected = []
    with TemporaryDirectory(dir=ROOT) as name, chdir(name):
        work = Path(name)/f"g451_z24_{model}_42"
        work.mkdir()
        os.chdir(work)
        first = work/'z39'
        first.mkdir()
        shutil.copyfile(ROOT/f'{model}_control.nml', first/'effective.nml')
        start, end = (690, 905) if model == 'l' else (621, 779)
        mock_output(first, 5, model, end, 1/40)
        save(first/'policy.json', dict(start_step=start, noutput=1, scheduled_aout=1/40))
        control = work/'q39.json'
        save(control, dict(model='q', step=779, aexp=1/40))
        number = 6
        if split:
            mid = work/'z34'
            mid.mkdir()
            with chdir(mid):
                save(mid/'policy.json', prepare(model, first, None, 5, 1/35))
                mock_output(mid, 6, model, 874, 1/35)
            first = mid
            number = 7
        parent = work/'z29'
        parent.mkdir()
        with chdir(parent):
            save(parent/'policy.json', prepare(model, first, control if model == 'l' else None, number-1, 1/30))
            mock_output(parent, number, model, 1240 if model == 'l' else 976, 1/30)
        peer = dict(model='q' if model == 'l' else 'l', step=976 if model == 'l' else 1240,
                    particles=0 if model == 'l' else 51043042, checkpoint_bytes=8192, aexp=1/30,
                    active_stars=0, cumulative_births=0, sinks=0, nonzero_particle_epochs=0)
        shutil.copyfile(ROOT/'zoom_hydro_runtime.sh', 'zoom_hydro_runtime.sh')
        original = (parent/'effective.nml').read_text()

        def reject(reason, partner=peer, count=ranks, parent_index=number):
            try:
                stage(model, parent, partner, parent_index, count, BUILDS)
            except (AssertionError, ValueError):
                assert not Path('effective.nml').exists() and not Path('ramses_final3d').exists()
                rejected.append(reason)
                return
            raise AssertionError('Accepted '+reason)

        reject('old allocation', count=ranks//4)
        reject('unmatched epoch', partner=dict(peer, aexp=.03))
        reject('stellar history', partner=dict(peer, cumulative_births=1))
        reject('sink present', partner=dict(peer, sinks=1))
        reject('invalid checkpoint', parent_index=5)
        data = parent/f'output_{number:05d}'/f'data_{number:05d}.h5'
        for serial in (1, 0):
            with h5py.File(data, 'r+') as f:
                f['sinks'].attrs.modify('nindsink', serial)
            if serial:
                reject('removed black hole')
        for old, new in (('cooling=.true.', 'cooling=.false.'), ('fbackup=1000000000', 'fbackup=50')):
            assert original.count(old) == 1
            (parent/'effective.nml').write_text(original.replace(old, new))
            reject(new)
        (parent/'effective.nml').write_text(original)
        save(Path('partner.json'), peer)
        result = json.loads(subprocess.check_output([sys.executable, '-sB', ROOT/'g451_rank_epoch.py',
                             model, parent, f'{number:05d}', str(ranks), BUILDS]))
        assert result['reader_ranks'] == ranks and result['output_number'] == number+1
        assert result['noutput'] == result['expected_new_dumps'] == 1
        assert result['scheduled_aout'] == 1/25 and result['expected_backups'] == 0
        staged = Path('effective.nml').read_text()
        changes = {new.strip().split('=')[0]: new.strip().split('=')[1] for old, new in
                   zip(original.splitlines(), staged.splitlines(), strict=True) if old != new}
        expected = dict(nrestart=str(number), nstepmax=str(result['start_step']+512), aout=format(1/25,'.17g'))
        if model == 'l':
            expected.update(ngridmax='0', npartmax='0')
        assert changes == expected
        assert not list(work.glob('output_*')) and not list(work.glob('backup_*'))
        (ROOT/f'{label}.nml').write_text(staged)
        save(Path('policy.json'), result)
        old = result['start_step']
        saved = dict(reader_ranks=ranks, writer_ranks=ranks//4, step=old, saved_aexp=1/30, model=model)
        save(Path('overlap.json'), saved)
        mock_output(work, number+1, model, old+200, 1/25, ranks)
        final = work/f'output_{number+1:05d}'/f'data_{number+1:05d}.h5'
        assert verify_output(work, model) == final
        for label2 in ('wrong writer', 'wrong output rank', 'changed feedback'):
            if label2 == 'wrong writer':
                save(Path('overlap.json'), dict(saved, writer_ranks=ranks))
            elif label2 == 'wrong output rank':
                with h5py.File(final, 'r+') as f:
                    f['header'].attrs.modify('ncpu', ranks//4)
            else:
                assert 'eps_star=0.01' in staged
                Path('effective.nml').write_text(staged.replace('eps_star=0.01', 'eps_star=0.02'))
            try:
                verify_output(work, model)
            except ValueError as err:
                assert label2 == 'wrong output rank'
                assert str(err) == f'Unexpected checkpoint writer {ranks//4}, expected {ranks}'
                rejected.append(label2)
            except AssertionError:
                assert label2 != 'wrong output rank'
                rejected.append(label2)
            else:
                raise AssertionError('Accepted '+label2)
            save(Path('overlap.json'), saved)
            with h5py.File(final, 'r+') as f:
                f['header'].attrs.modify('ncpu', ranks)
            Path('effective.nml').write_text(staged)
        assert verify_output(work, model) == final
        return dict(model=model, split=split, changes=changes, rejected=rejected,
                    writer=result['writer_ranks'], reader=ranks, output=number+1,
                    binary_sha256=result['binary_sha256'])


def chained(model):
    high = 32 if model == 'l' else 64
    start, end = (690, 905) if model == 'l' else (621, 779)
    other = 'q' if model == 'l' else 'l'
    trials = []
    with TemporaryDirectory(dir=ROOT) as name:
        parent = Path(name)/'z39'
        parent.mkdir()
        shutil.copyfile(ROOT/f'{model}_control.nml', parent/'effective.nml')
        mock_output(parent, 5, model, end, 1/40)
        save(parent/'policy.json', dict(start_step=start, start_aexp=0.020007157295233967,
             noutput=1, scheduled_aout=1/40, periodic_steps=10**9, expected_new_dumps=1, expected_backups=0))
        for route, number, a, z in (('early', 5, 1/40, 29), ('follow', 6, 1/30, 24)):
            run = Path(name)/f'g451_z{z}_{model}_999'
            run.mkdir()
            partner = dict(model=other, step=910, particles=0 if other == 'q' else 51043042,
                           checkpoint_bytes=8192, aexp=a, active_stars=0, cumulative_births=0,
                           sinks=0, nonzero_particle_epochs=0)
            with chdir(run):
                shutil.copyfile(ROOT/'zoom_hydro_runtime.sh', 'zoom_hydro_runtime.sh')
                path = parent/f'output_{number:05d}/data_{number:05d}.h5'
                rejected = []
                if model == 'l':
                    with h5py.File(path, 'r+') as f:
                        old = f[SOURCE][RANK]
                        f[SOURCE][RANK] = 32 if old == 8 else 8
                    try:
                        stage(model, parent, partner, number, high, BUILDS, route)
                    except WriterMismatch:
                        rejected.append('inconsistent stellar writer')
                    else:
                        raise AssertionError('Accepted inconsistent source')
                    with h5py.File(path, 'r+') as f:
                        f[SOURCE][RANK] = old
                try:
                    stage(model, parent, partner, number, high, BUILDS, 'standard')
                except (ValueError, AssertionError):
                    rejected.append('wrong restart route')
                else:
                    raise AssertionError('Accepted legacy writer')
                assert not Path('effective.nml').exists() and not Path('ramses_final3d').exists()
                save(Path('partner.json'), partner)
                policy = json.loads(subprocess.check_output([sys.executable, '-sB', ROOT/'g451_rank_epoch.py',
                                    model, parent, f'{number:05d}', str(high), BUILDS, route]))
                old = high//4 if route == 'early' else high
                assert policy['writer_ranks'] == old and policy['reader_ranks'] == high
                assert policy['preserve_hilbert'] == (old == high)
                assert policy['scheduled_aout'] == 1/(1+z) and policy['redshift'] == z
                assert policy['noutput'] == policy['expected_new_dumps'] == 1
                assert not policy['expected_backups'] and policy['start_step'] == end
                assert not list(run.glob('output_*')) and not list(run.glob('backup_*'))
                save(Path('policy.json'), policy)
                save(Path('overlap.json'), dict(writer_ranks=old, reader_ranks=high, model=model,
                                                step=end, saved_aexp=a))
                end += 190
                mock_output(run, number+1, model, end, 1/(1+z), high)
                assert check_binary(run, model) == run/f'output_{number+1:05d}/data_{number+1:05d}.h5'
                shutil.copyfile('effective.nml', ROOT/f'{model}_{route}.nml')
                trials.append(dict(model=model, route=route, reader=high, writer=old,
                                   preserve=policy['preserve_hilbert'], z=z, rejected=rejected))
            parent = run
    return trials


if __name__ == '__main__':
    assert not sys.flags.optimize
    trials = [exercise('l', False), exercise('q', False), exercise('q', True)]
    save(ROOT/'staging.json', dict(example_headers=True, hydro_launched=False, trials=trials,
                                  chained=chained('l')+chained('q')))
