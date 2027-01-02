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
from g451_rank_epoch import FIXED_EPOCHS, edit_hydro_transport, prepare as stage, verify_output
from g451_writer import RANK, SOURCE, WriterMismatch
from g451_population import DM, PENDING
from g451_same import stage as stage_pair, budget
from peak_qpp_p3_epoch import particle_inventory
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
    evidence = json.loads((ROOT/'writers.json').read_text())
    source = evidence['native_l' if key == 'corrected' else key]
    with h5py.File(source['path'], 'r') as src:
        values = src[SOURCE][:]
    assert hashlib.sha256(values).hexdigest() == source['source_sha256']
    if key == 'corrected':
        # The archived comparison found only one change in the stellar table.
        # Build the test table from the original snapshot and the recorded rank.
        comparison = evidence['comparison']
        assert comparison['changed_dataset'] == SOURCE and comparison['changed_float64_indices'] == [RANK]
        assert values[RANK] == comparison['old_value'] and writer == comparison['new_value']
        values[RANK] = writer
    assert hashlib.sha256(values).hexdigest() == evidence[key]['source_sha256']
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


def add_population(run, model, number, old_count, *, pre_stellar=False):
    """Populate only the stellar tail of a sparse synthetic checkpoint."""
    dm = 51043042 if model == 'l' else 0
    # Cross the old eight-sink boundary only after the first expansion.
    bh = 0 if pre_stellar else (9 if number >= 7 else int(model == 'l'))
    cloud = 2109*bh
    stars = 0 if pre_stellar else old_count + 1
    total = dm+stars+cloud
    idx = f'{number:05d}'
    folder = run/f'output_{idx}'
    path = folder/f'data_{idx}.h5'
    with h5py.File(path, 'r+') as f:
        p, s = f['particles'], f['sinks']
        s.attrs.update(dict(nsink=bh, nindsink=bh, agn_state_schema=2, agn_rt_enabled=0))
        if bh:
            s['msink'] = np.full(bh, .03125)
            s['idsink'] = np.arange(1, bh+1)
            for key in PENDING:
                s[key] = np.zeros(bh)
        p.attrs.update(dict(npart_total=total, nstar_tot=stars))
        p['npart_per_cpu'][0] = total
        for key in ('ptypep','identity','birth_epoch','mass','mp0','metallicity','tpp','indtab'):
            dtype = '<i8' if key in ('ptypep','identity') else '<f8'
            chunks = (min(total, 8192),) if total else None
            p.create_dataset(key, (total,), dtype=dtype, chunks=chunks)
        selected = slice(dm, dm+stars)
        p['ptypep'][selected] = 1
        p['identity'][selected] = dm+1+np.arange(stars)
        p['birth_epoch'][selected] = -22.
        p['tpp'][selected] = -1.
        p['indtab'][selected] = .01
        p['mass'][selected] = 2.e-9
        p['mp0'][selected] = 3.e-9
        if bh:
            p['ptypep'][dm+stars:] = 2
            p['identity'][dm+stars:] = -np.repeat(np.arange(1, bh+1), 2109)
            p['mass'][dm+stars:] = .03125/2109
        inv = particle_inventory(f)
    labels = ['particles', 'dark matter particles', 'star particles', 'sink particles',
              'cloud particles (including sinks)']
    (folder/f'header_{idx}.txt').write_text(''.join(f'Total number of {k}\n{v}\n'
            for k,v in zip(labels,(total,dm,stars,bh,cloud),strict=True)))
    state = json.loads((run/'summary.json').read_text())
    save(run/'summary.json', dict(state, checkpoint_bytes=path.stat().st_size, **inv))
    return path


def paired_budget(root, parents, z):
    """Make synthetic step times and accounting for the two staged checkpoints."""
    out = Path(root)/f'check_{z}'
    out.mkdir()
    table, jobs = {}, {'l':'501', 'q':'502'}
    for m, folder in parents.items():
        p = json.loads((folder/'policy.json').read_text())
        state = json.loads((folder/'summary.json').read_text())
        idx = format(p['output_number'], '05d')
        ranks, first = p['reader_ranks'], p['start_step']
        count = state['step']-first
        assert count == ({9:564, 4:524}.get(z, 190) if m == 'l' else 190)
        info = folder/f'output_{idx}'/f'info_{idx}.txt'
        info.write_text(f"ncpu = {ranks}\nnstep_coarse = {state['step']}\naexp = {state['aexp']}\n"
                        "omega_m = 0.0493017\nomega_l = 0.9506983\nomega_k = 0\n")
        key = 'after_cooling' if m=='l' else 'after_native_birth'
        epochs = np.linspace(p['start_aexp'], state['aexp'], count+1)
        if z in (14,7,1) and m == 'l':
            # At z14 test 80 per cent of the 12-step LLF increment at z39.
            advance = .8 * .000900044079214889 if z == 14 else .0008986116
            tail = state['aexp'] * np.exp(-np.arange(14, -1, -1) * advance)
            epochs = np.concatenate((np.linspace(p['start_aexp'], tail[0], count-13)[:-1], tail))
        with (folder/'rank_0.log').open('w') as f:
            for i,a in enumerate(epochs[1:],1):
                print(f'RAR_GLOBAL_INVENTORY_V1{key} {first+i-1} {a:.17g}',file=f)
                print(f'Total running time: {100*i}.0 s',file=f)
        row = dict(State='COMPLETED', ExitCode='0:0', AllocCPUS=ranks, ElapsedRaw=100*(count+1), JobIDRaw=jobs[m])
        table[jobs[m]] = row
        table[jobs[m]+'.0'] = dict(row, NTasks=ranks, MaxRSS='4000000K')
    with chdir(out):
        plan = stage_pair(parents, jobs, z, table, BUILDS, ROOT/'zoom_hydro_runtime.sh')
    assert plan['fits'] and plan['submitted'] is False and plan['target_z'] == FIXED_EPOCHS[f'same{z}'][1]
    if z in (14,7,1):
        estimate = plan['models']['l']['resources']['full_window_estimate']
        assert max(window['steps'] for window in estimate['windows'].values()) == {14:564, 7:524, 1:772}[z]
        number_l = json.loads((parents['l']/'policy.json').read_text())['output_number']
        short_limit = budget(parents['l'], 'l', number_l, table, '501', 1/(1+plan['target_z']))
        assert short_limit['memory_headroom_ok'] and not short_limit['fits']
    for m in ('l','q'):
        reserve = plan['models'][m]['resources']['workspace_gib_per_rank']
        expected = 8192*(2000-8) + (256*(2**20-65536) if m == 'q' else 0)
        assert reserve == (expected/2**30 if z == 29 else 0.)
    if z == 29:
        table['502.0']['MaxRSS'] = '4900000K'
        assert 4900000*1.25 < 6*1024**2
        assert not budget(parents['q'], 'q', 6, table, '502', 1/25)['memory_headroom_ok']
    table['502.0']['MaxRSS'] = '6000000K'
    number = json.loads((parents['q']/'policy.json').read_text())['output_number']
    high = budget(parents['q'], 'q', number, table, '502', 1/(1+plan['target_z']))
    assert not high['fits'] and not high['memory_headroom_ok']
    return plan


def steady():
    """Exercise the fixed-rank CLI with both partners after the first birth."""
    tested, rejections = [], []
    with TemporaryDirectory(dir=ROOT) as name:
        parents = {}
        for model, end in [('l',905), ('q',779)]:
            p = Path(name)/f'g451_z39_{model}_111'
            p.mkdir()
            mock_output(p, 5, model, end, 1/40)
            transport = 'llf_sonic_minmod'
            save(p/'policy.json', dict(start_step=690 if model == 'l' else 621,
                 start_aexp=0.020007157295233967, noutput=1, scheduled_aout=1/40,
                 periodic_steps=10**9, expected_new_dumps=1, expected_backups=0,
                 hydro_transport=transport))
            control = (ROOT/f'{model}_control.nml').read_text()
            (p/'effective.nml').write_text(edit_hydro_transport(control, transport))
            parents[model] = p
        intervals = (('early', 5, 1/40, 29), ('same29', 6, 1/30, 24),
                     ('same24', 7, 1/25, 19), ('same19', 8, 1/20, 14),
                     ('same14', 9, 1/15, 9), ('same9', 10, 1/10, 7), ('same7', 11, 1/8, 4),
                     ('same4', 12, 1/5, 3), ('same3', 13, 1/4, 2),
                     ('same2', 14, 1/3, 1), ('same1', 15, 1/2, 0))
        for route, number, a, z in intervals:
            new = {}
            plan = paired_budget(name, parents, FIXED_EPOCHS[route][0]) if route != 'early' else None
            for model, high, other in [('l',32,'q'),('q',64,'l')]:
                run = Path(name)/f'g451_z{z}_{model}_999'
                run.mkdir()
                parent, peer = parents[model], parents[other]
                partner = json.loads((peer/'summary.json').read_text())
                with chdir(run):
                    shutil.copyfile(ROOT/'zoom_hydro_runtime.sh', 'zoom_hydro_runtime.sh')
                    save(Path('partner.json'),partner)
                    args = [sys.executable, '-sB', ROOT/'g451_rank_epoch.py', model, parent,
                            f'{number:05d}', str(high), BUILDS, route]
                    if route != 'early':
                        args.append(peer)
                        if number == 6:
                            try:
                                stage(model, parent, partner, number, high, BUILDS, 'follow')
                            except AssertionError:
                                rejections.append(model+' legacy pre-stellar route')
                            else:
                                raise AssertionError('changed an existing pre-stellar gate')
                        if model == 'l' and number == 6:
                            path = parent/'output_00006/data_00006.h5'
                            with h5py.File(path, 'r+') as f:
                                f['particles/identity'][-1] = 2**32-1
                            try:
                                stage(model, parent, partner, number, high, BUILDS, route, peer=peer)
                            except ValueError as exc:
                                assert 'lost cloud sign' in str(exc)
                                rejections.append('cloud sign')
                            else:
                                raise AssertionError('accepted bad cloud index')
                            with h5py.File(path, 'r+') as f:
                                f['particles/identity'][-1] = -1
                                f['sinks/agn_heat_pending_erg'][0] = -1.
                            try:
                                stage(model, parent, partner, number, high, BUILDS, route, peer=peer)
                            except ValueError as exc:
                                assert 'invalid pending AGN' in str(exc)
                                rejections.append('AGN ledger')
                            else:
                                raise AssertionError('accepted invalid feedback')
                            with h5py.File(path, 'r+') as f:
                                f['sinks/agn_heat_pending_erg'][0] = 0.
                        assert not Path('effective.nml').exists() and not Path('ramses_final3d').exists()
                    policy = json.loads(subprocess.check_output(args))
                    if plan is not None:
                        staged = plan['models'][model]
                        assert staged['effective_sha256'] == hashlib.sha256(Path('effective.nml').read_bytes()).hexdigest()
                        assert staged['policy']['population'] == policy['population']
                    rank = high//4 if route=='early' else high
                    assert policy['writer_ranks'] == rank and policy['reader_ranks'] == high
                    assert policy['preserve_hilbert'] == (high == rank)
                    first = policy['start_step']
                    save(Path('policy.json'),policy)
                    save(Path('overlap.json'),dict(writer_ranks=rank, reader_ranks=high, model=model,
                                                   step=first, saved_aexp=a))
                    steps = {'same14':564, 'same7':524, 'same1':772}.get(route,190) if model == 'l' else 190
                    mock_output(run, number+1, model, first+steps, 1/(1+z), high)
                    out = add_population(run, model, number+1, number-5)
                    assert check_binary(run, model) == out
                    if route != 'early':
                        deck = (parent/'effective.nml').read_text().splitlines()
                        actual = Path('effective.nml').read_text().splitlines()
                        edits = [v.strip() for u,v in zip(deck,actual,strict=True) if u != v]
                        extended = route == 'same14' and model == 'l'
                        limit = 1024 if number >= 11 or extended else 512
                        assert policy.get('coarse_step_limit') == (1024 if extended else None)
                        expected = [f'aout={1/(1+z):.17g}', f'nrestart={number}', f'nstepmax={first+limit}']
                        if route == 'same29':
                            expected.append('nsinkmax=2000')
                            if model == 'q':
                                expected.append('nparttot=67108864')
                        assert sorted(edits) == sorted(expected)
                        assert policy['sink_capacity'] == 2000
                        assert policy['particle_total'] == (67108864 if model == 'q' else 256000000)
                        assert policy['noutput'] == policy['expected_new_dumps'] == 1
                        assert policy['expected_backups'] == 0 and not list(run.glob('backup_*'))
                        assert policy['scheduled_aout'] == 1/(1+z)
                        shutil.copyfile('effective.nml', ROOT/f'{model}_{route}.nml')
                        state = policy['population'][model]
                        assert state['species']['stars']==number-5
                        expected_id = DM[model]+number-4
                        event = f'RAR_STELLAR_BIRTH_V1 {first} 20 1 {expected_id} -1 1 3e-9 1 1 0 0 0 0\n'
                        for i in range(high):
                            Path(f'rank_{i}.log').write_text(event if i==high-1 else '')
                        orig = parent/f'output_{number:05d}/data_{number:05d}.h5'
                        cmd = [sys.executable, '-sB', ROOT/'g451_population.py', model, orig, out, str(high), parent]
                        check = json.loads(subprocess.check_output(cmd))
                        assert check['after']['sink_ids'] == list(range(1, 10))
                        assert check['before'] == state and check['preserved_stars']==number-5
                        assert check['new_stars']==1 and check['after']['species']['stars']==number-4
                        if route == 'same24':
                            Path(f'rank_{high-1}.log').write_text('')
                            result = subprocess.run(cmd, capture_output=True)
                            assert result.returncode and b'birth ledger and new IDs disagree' in result.stderr
                            rejections.append(model+' missing birth')
                        tested.append(dict(model=model, ranks=high, z=z, coarse_steps=steps, step_cap=limit,
                                           changes=edits, before=state['species'],
                                           after=check['after']['species'], preserved=check['preserved_stars'],
                                           hydro_transport=policy['hydro_transport']))
                new[model] = run
            parents = new
    expected_coverage = {(model, redshift)
                         for _, _, _, redshift in intervals[1:]
                         for model in ("l", "q")}
    assert len(rejections) == 6
    assert len(tested) == len(expected_coverage)
    assert {(row["model"], row["z"]) for row in tested} == expected_coverage
    return dict(synthetic_population=True, synthetic_clocks=True, resubmitted=False,
                paired_decks_verified=True, excess_memory_rejected=True, intervals=tested, rejected=rejections)


if __name__ == '__main__':
    assert not sys.flags.optimize
    trials = [exercise('l', False), exercise('q', False), exercise('q', True)]
    save(ROOT/'staging.json', dict(example_headers=True, hydro_launched=False, trials=trials,
                                  chained=chained('l')+chained('q'), fixed=steady()))
