"""Exercise the recovered G451 restart and its Slurm graph without evolving gas."""
from contextlib import chdir
from copy import deepcopy
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import h5py

import g451_forward as forward
import g451_rank_epoch as restart
from g451_birth_conditions import check_binary
from g451_resources import read_accounting
from g451_writer import check
from g451_z39_q64 import preflight as stage_q64
from test_g451_rank_epoch import add_population, mock_output, save

ROOT = Path.cwd()
BASE = forward.BASE
CHECKPOINT = 0.020007157295233967


def stamps(path, policy, state, bill, ranks, job, dt):
    n = state['step']-policy['start_step']
    tag = 'after_cooling' if state['model']=='l' else 'after_native_birth'
    with (path/'rank_0.log').open('x') as log:
        for i in range(1,n+1):
            a = policy['start_aexp']+(state['aexp']-policy['start_aexp'])*i/n
            print('RAR_GLOBAL_INVENTORY_V1'+tag,policy['start_step']+i-1,a,file=log)
            print('Total running time:', dt*i+45, 's', file=log)
    info = path/'output_00005/info_00005.txt'
    info.write_text(f"ncpu={ranks}\nnstep_coarse={state['step']}\naexp={state['aexp']}\n"+
                    "omega_m=0.0493017\nomega_k=0\nomega_l=0.9506983\n")
    bill.update(JobIDRaw=job, ElapsedRaw=str(dt*n+110))


def example(root, jobs, table, *, l_ranks=8):
    paths = {}
    l_sample, l_seconds = ('1804770', 219) if l_ranks == 8 else ('1897532', 72)
    for model, sample, step0, step1, ranks, dt in (
        ('l',l_sample,772,1020,l_ranks,l_seconds),('q','1897270',621,779,64,122)):
        job = jobs[model]
        path = root/f'g451_z39_{model}_{job}'
        paths[model] = path
        path.mkdir()
        shutil.copyfile(ROOT/f'{model}_control.nml',path/'effective.nml')
        shutil.copyfile(forward.TOOLS/'zoom_hydro_runtime.sh',path/'zoom_hydro_runtime.sh')
        mock_output(path,5,model,step1,1/40,ranks)
        state = forward.load(path/'summary.json')
        state['leaves'] = forward.load(ROOT/f'{model}_baseline.json')['leaves']
        save(path/'summary.json',state)
        for suffix in ('','.0'):
            table[job+suffix] = dict(table[sample+suffix])
        policy = dict(start_step=step0,start_aexp=CHECKPOINT,scheduled_aout=1/40,noutput=1,
            expected_new_dumps=1,expected_backups=0,periodic_steps=10**9,
            namelist=str(path/'effective.nml'))
        if model=='q':
            policy.update(model='q',route='recover64',nstepmax=1133,input_number=4,
                          output_number=5,writer_ranks=16,reader_ranks=64)
            (path/'ramses_final3d').symlink_to(BASE/'builds'/restart.LAYOUT['q'][0]/'source/bin/ramses_final3d')
            with h5py.File(path/'output_00005/data_00005.h5','r+') as f:
                f['header'].attrs['qumond_force_enabled'] = 1
                save(path/'writer.json',check(f,'q',64))
            state['checkpoint_bytes'] = (path/'output_00005/data_00005.h5').stat().st_size
            save(path/'summary.json',state)
            save(path/'overlap.json',dict(step=621,saved_aexp=CHECKPOINT,writer_ranks=16,
                reader_ranks=64,model='q',verified_updates=list(range(621,625)),max_residual=9.e-10))
        save(path/'policy.json',policy)
        stamps(path,policy,state,table[job],ranks,job,dt)
    return paths


def first_birth(model, parent, child, policy):
    origin = add_population(parent, model, 5, 0, pre_stellar=True)
    final = add_population(child, model, 6, 0)
    old_header = origin.with_name('header_00005.txt')
    lines = old_header.read_text().splitlines()
    dm = int(lines[3])
    if model == 'l':
        lines[3], lines[9] = '0', str(dm)
        old_header.write_text('\n'.join(lines)+'\n')
    ranks, writer = policy['reader_ranks'], policy['writer_ranks']
    event = f'RAR_STELLAR_BIRTH_V1 {policy["start_step"]} 20 1 {dm+1} -1 1 3e-9 1 1 0 0 0 0\n'
    ledger = child/f'rank_{ranks-1}.log'
    for i in range(ranks):
        (child/f'rank_{i}.log').write_text('')
    ledger.write_text(event)
    cli = [sys.executable, '-sB', forward.TOOLS/'g451_population.py', model]
    args = [origin, final, str(ranks), parent, str(writer)]
    audit = json.loads(subprocess.check_output(cli+args, cwd=child))
    assert (audit['before']['ranks'], audit['after']['ranks']) == (writer, ranks)
    assert ('legacy_text_header' in audit['before']) == (model == 'l')
    assert audit['preserved_stars'] == 0 and audit['new_stars'] == 1
    assert audit['after']['species']['stars'] == 1 and audit['new_initial_mass'] == 3.e-9
    assert abs(audit['new_stellar_mass_returned']-1.e-9) < 1.e-23
    if model == 'l':
        lines[9] = str(dm+1)
        old_header.write_text('\n'.join(lines)+'\n')
        result = subprocess.run(cli+args, cwd=child, capture_output=True)
        assert result.returncode and b'writer or text header disagrees with HDF5' in result.stderr
        lines[9] = str(dm)
        old_header.write_text('\n'.join(lines)+'\n')
    if model == 'q':
        with h5py.File(origin, 'r+') as data:
            data['sinks'].attrs.modify('nindsink', 1)
        result = subprocess.run(cli+args, cwd=child, capture_output=True)
        assert result.returncode and b'parent must precede star formation' in result.stderr
        with h5py.File(origin, 'r+') as data:
            data['sinks'].attrs.modify('nindsink', 0)
    ledger.write_text('')
    result = subprocess.run(cli+args, cwd=child, capture_output=True)
    assert result.returncode and b'birth ledger and new IDs disagree' in result.stderr
    return audit


def check_rotation_review(root, z):
    stage, epoch = f'z{z}', 1/(1+z)
    source = root/'g451_pair_update_282'
    rar = root/'g451_rar_epoch_283'
    resolution = root/'g451_resolution_284'
    selected = dict(first_star_id=12, centre_box=[.2, .3, .4], stars=9, stellar_mass_msun=500.)
    def frame(stars, lost):
        omissions = dict(defined_axes=stars-lost, undefined_axes=lost,
                         maximum_axis_change_deg=177. if stars > lost else None)
        return dict(selected, stars=stars, kinematics=dict(spin_axis=[0., 0., 1.],
                                                           leave_one_out_spin=omissions))
    report = dict(stage=stage, aexp=epoch, proper_radii_kpc=[.25, .5, 1., 2.],
                  models={m: dict(selected=selected.copy(), group=frame(9, 0),
                                  rings=[dict(radius_kpc=r, vphi_kms=v)
                                         for r, v in zip([.25, .5, 1., 2.], speed, strict=True)])
                          for m, speed in (('l', [10., -12., 20., 40.]), ('q', [-10., -12., -20., -40.]))})
    for folder in (source, rar, resolution):
        folder.mkdir()
        (folder/'snapshots.txt').write_text(f'{stage} l.h5 q.h5\n')
        save(folder/'report.json', dict(scope='pair', stage=stage))
    for folder, name in ((rar, 'RAR_EPOCH'), (resolution, 'RESOLUTION')):
        (folder/'COMPLETE').write_text(f'G451_{name}_VERIFIED {stage}\n')
        (folder/'revision.txt').write_text('a'*40+'\n')

    def manifests(folder, artifacts, inputs):
        for manifest, paths in (
            ('parents.sha256', [source/'snapshots.txt', source/'report.json']),
            ('inputs.sha256', inputs),
            ('artifacts.sha256', artifacts + ['parents.sha256', 'inputs.sha256', 'revision.txt']),
        ):
            with (folder/manifest).open('w') as stream:
                subprocess.run(['sha256sum', *paths], cwd=folder, stdout=stream, check=True)

    def finalize(counts):
        save(rar/'pair.json', report)
        manifests(rar, ['pair.json'], ['snapshots.txt', 'report.json'])
        shutil.copyfile(rar/'pair.json', resolution/'stellar_rar.json')
        stellar = {m: dict(stellar_association=report['models'][m]['selected'], aexp=epoch) for m in ('l', 'q')}
        stellar['l']['overdensity_at_stellar_centre'] = dict(
            centre_box=selected['centre_box'], status='radius_bracketed',
            fine_cdm_count_bounds=counts, finest_cdm_target=1_000_000)
        save(resolution/'resolution.json', dict(stage=stage, z=z, verified_rar_report=True, models=stellar))
        manifests(resolution, ['resolution.json'], ['snapshots.txt', 'report.json', 'stellar_rar.json'])

    with patch.object(forward, 'ANALYSIS', root):
        for common_radii in ([], [.25], [.25, .5], [.25, 1.], [1., 2.]):
            report['common_streaming_rings'] = [dict(radius_kpc=r) for r in common_radii]
            finalize([900_000, 1_100_000])
            result = forward.review_rotation('a'*40, z, '282', '283', '284')
            assert result['common_radii_proper_kpc'] == common_radii
            assert result['decision'] == 'continue_hydro'
            if common_radii == [1., 2.]:
                assert result['candidate_intervals_proper_kpc'] == [[1., 2.]]
                assert result['lcdm_resolution']['count_bounds'] == [900_000, 1_100_000]
            else:
                assert not result['candidate_intervals_proper_kpc']

        finalize([1_000_000, 1_100_000])
        result = forward.review_rotation('a'*40, z, '282', '283', '284')
        assert result['decision'] == 'compare_stellar_frame_curves'
        assert result['single_star_dependent_models'] == []
        for model, stars, lost in [('q', 2, 2), ('l', 9, 1)]:
            row = report['models'][model]
            row['selected']['stars'] = stars
            row['group'] = frame(stars, lost)
            finalize([1_000_000, 1_100_000])
            follow = forward.review_rotation('a'*40, z, '282', '283', '284')
            assert follow['decision'] == 'continue_hydro'
            assert follow['single_star_dependent_models'] == [model]
            assert follow['lcdm_resolution'] == result['lcdm_resolution']
            assert follow['candidate_intervals_proper_kpc'] == [[1., 2.]]
            row['selected']['stars'] = 9
            row['group'] = frame(9, 0)
        report['models']['q']['group']['first_star_id'] += 1
        finalize([1_000_000, 1_100_000])
        try:
            forward.review_rotation('a'*40, z, '282', '283', '284')
        except ValueError as error:
            assert 'different stellar association' in str(error)
        else:
            raise AssertionError('A different group supplied the stellar axis')
        report['models']['q']['group'] = frame(9, 0)
        finalize([1_000_000, 1_100_000])
        for rar_job, resolution_job in (('0', '284'), ('283', '0'), ('283', '285')):
            missing = forward.review_rotation('a'*40, z, '282', rar_job, resolution_job)
            assert missing['decision'] == 'continue_hydro' and missing['lcdm_resolution'] is None

        for folder, label in ((rar, 'RAR'), (resolution, 'resolution')):
            (folder/'snapshots.txt').write_text(f'{stage} different_l.h5 q.h5\n')
            finalize([1_000_000, 1_100_000])
            try:
                forward.review_rotation('a'*40, z, '282', '283', '284')
            except ValueError as error:
                assert f'{label} used a different paired output' in str(error)
            else:
                raise AssertionError('An analysis of another pair passed the continuation check')
            shutil.copyfile(source/'snapshots.txt', folder/'snapshots.txt')
    return result


def check_qumond_advance(root, parents, jobs, plan):
    q = parents['q']
    staged = plan['models']['q']
    child = root/'g451_z29_q_193'
    child.mkdir()
    with chdir(child):
        shutil.copyfile(forward.TOOLS/'zoom_hydro_runtime.sh', 'zoom_hydro_runtime.sh')
        policy = restart.prepare('q', q, None, 5, 64, BASE/'builds', 'qfirst39')
        assert restart.digest(Path('effective.nml')) == staged['effective_sha256']
        assert policy['population'] == {'q': staged['policy']['population']['q']}
        save(child/'policy.json', policy)
        (child/'output_00005').symlink_to(q/'output_00005')
        mock_output(child, 6, 'q', 959, 1/30, 64)
        add_population(child, 'q', 6, 0, pre_stellar=True)
        save(child/'overlap.json', dict(model='q', step=779, writer_ranks=64, reader_ranks=64,
                                        saved_aexp=1/40))
        (child/'COMPLETE').write_text('G451_Z29_VERIFIED q\n')
        (child/'revision.txt').write_text('c'*40+'\n')
        for name in ('artifacts.sha256', 'checkpoint.sha256'):
            (q/name).write_text(restart.digest(q/'summary.json')+'  summary.json\n')
        for name, sources in (('inputs.sha256', [q/'artifacts.sha256', q/'checkpoint.sha256']),
                              ('logs.sha256', [Path('revision.txt')]),
                              ('checkpoint.sha256', [Path('output_00006/data_00006.h5')]),
                              ('artifacts.sha256', [Path('policy.json'), Path('inputs.sha256')])):
            (child/name).write_text(''.join(f'{restart.digest(p)}  {p}\n' for p in sources))
        own = restart.same_parent(child, 'q', 6, forward.load(child/'summary.json'), 'same29')
        assert own['step'] == 959

    with patch.object(forward, 'RUNS', root):
        reused, receipt = forward.checked_advance('193', q, staged, {'State': 'COMPLETED', 'ExitCode': '0:0'})
        assert reused == '193' and receipt['checkpoint_manifest_sha256'] == restart.digest(child/'checkpoint.sha256')
        complete = plan | dict(qumond_advance=receipt)
        ready = []
        def accept(args):
            ready.append(args)
            return str(700+len(ready))
        done = forward.dispatch('a'*40, '195', 39, jobs, '195', 'a'*40, complete,
                                root/'verified_q_claim', accept, reused_q=reused)
        assert done['q'] == '193' and len(ready) == 5
        assert '--dependency=afterok:195:701' in ready[1] and ready[1][-2:] == ['701', '193']
        assert not any('--job-name=rar-g451-z29-q' in cmd for cmd in ready)
        changed = complete | dict(qumond_advance=receipt | dict(checkpoint_manifest_sha256='0'*64))
        try:
            forward.dispatch('a'*40, '195', 39, jobs, '195', 'a'*40, changed,
                             root/'invalid_q_claim', accept, reused_q=reused)
        except ValueError as exc:
            assert 'checkpoint receipt' in str(exc) and len(ready) == 5
        else:
            raise AssertionError('A changed checkpoint receipt allowed submission')
        assert forward.reuse_qumond('193', q, staged, {'State': 'CANCELLED by 100'}) is None
        try:
            forward.reuse_qumond('193', q, staged | {'effective_sha256': '0'*64},
                                 {'State': 'COMPLETED', 'ExitCode': '0:0'})
        except ValueError as exc:
            assert 'different continuation input' in str(exc)
        else:
            raise AssertionError('Reused QUMOND with a different namelist')
    submission = (f"sbatch --parsable /tmp/g451_resume.sbatch {'c'*40} "
                  f"g451 --qumond-z39 {jobs['q']} q {staged['effective_sha256']} 194")
    with patch.object(forward.subprocess, 'check_output', return_value=submission):
        assert forward.reuse_qumond('193', q, staged, {'State': 'PENDING'}) == '193'
        try:
            forward.reuse_qumond('193', q, staged | {'effective_sha256': '0'*64}, {'State': 'RUNNING'})
        except ValueError as exc:
            assert 'different queued QUMOND input' in str(exc)
        else:
            raise AssertionError('Reused queued QUMOND with a different namelist')

    commands = []
    def submit(args):
        commands.append(args)
        return str(199+len(commands))
    result = forward.dispatch('a'*40, '195', 39, jobs, '195', 'a'*40, plan,
                              root/'qfirst_claim', submit, reused_q='193')
    assert result['q'] == '193' and result['l'] == '200'
    assert len(commands) == 5 and '--dependency=afterok:195:200:193' in commands[1]
    assert not any('--job-name=rar-g451-z29-q' in command for command in commands)
    with patch.dict(forward.os.environ, {'SLURM_JOB_ID': '195'}), \
            patch.object(forward, 'pair_paths', side_effect=StopIteration) as lookup:
        try:
            forward.main('a'*40, '39', jobs['l'], jobs['q'], '195', 'a'*40, '195', '193')
        except StopIteration:
            pass
        lookup.assert_called_once_with(39, jobs, '195', 'a'*40, '195')
        for pair_pin, later in (('b'*40, '193'), ('a'*40, '195')):
            try:
                forward.main('a'*40, '39', jobs['l'], jobs['q'], '195', pair_pin, '195', later)
            except ValueError as exc:
                assert 'invalid job binding' in str(exc)
            else:
                raise AssertionError('Accepted an unrelated analysis or duplicate hydro job')
        lookup.reset_mock()
        try:
            forward.main('a'*40, '39', jobs['l'], jobs['q'], '194', 'b'*40, '194', '193')
        except StopIteration:
            pass
        lookup.assert_called_once_with(39, jobs, '194', 'b'*40, '194')


def test():
    with TemporaryDirectory(dir=ROOT) as key, chdir(key):
        root = Path(key)
        actual = root/'actual'
        actual.mkdir()
        with chdir(actual):
            stage_q64()
            assert Path('effective.nml').read_bytes()==(ROOT/'q_control.nml').read_bytes()
        retry = root/'llf'
        retry.mkdir()
        transport = 'llf_sonic_minmod'
        with chdir(retry):
            stage_q64(transport)
            deck = Path('effective.nml').read_text()
            control = (ROOT/'q_control.nml').read_text()
            changes = [(before, after)
                       for before, after in zip(control.splitlines(), deck.splitlines(), strict=True)
                       if before != after]
            assert changes == [(' slope_type=1', ' slope_type=9'),
                               (" riemann='hllc'", " riemann='llf'")]
            unsafe = restart.replace(deck,'pressure_fix','.false.','.true.')
            try:
                restart.verify_template(unsafe,'q',transport)
            except AssertionError:
                pass
            else:
                raise AssertionError('An unapproved pressure fix passed the template check')

        table = read_accounting(ROOT/'rss_test.psv')
        jobs = dict(l='92',q='91')
        paths = example(root,jobs,table)
        old = paths['l']/'effective.nml'
        old.write_text(restart.edit_hydro_transport(old.read_text(), transport))
        policy = paths['l']/'policy.json'
        save(policy, forward.load(policy) | dict(hydro_transport=transport))
        data = restart.verify_recovered_q39(paths['q'])
        with h5py.File(data,'r+') as f:
            f['header'].attrs.modify('ncpu',16)
        try:
            restart.verify_recovered_q39(paths['q'])
        except ValueError as error:
            assert 'writer' in str(error)
        else:
            raise AssertionError('A 16-rank header passed a 64-rank recovery check')
        with h5py.File(data,'r+') as f:
            f['header'].attrs.modify('ncpu',64)
        for name in ('policy.json','overlap.json'):
            path = paths['q']/name
            save(path, forward.load(path) | dict(hydro_transport=transport))
        shutil.copyfile(retry/'effective.nml', paths['q']/'effective.nml')
        assert restart.verify_recovered_q39(paths['q']) == data

        plan = forward.plan_first(paths,jobs,table,BASE/'builds',ROOT)
        for model in ('l', 'q'):
            assert plan['models'][model]['policy']['hydro_transport'] == transport
            settings = {line.strip() for line in (root/model/'effective.nml').read_text().splitlines()}
            assert {"riemann='llf'", "slope_type=9"} <= settings
        expected = {'l':(8,32,False),'q':(64,64,True)}
        for m, (w,r,preserve) in expected.items():
            p = plan['models'][m]['policy']
            assert (p['writer_ranks'],p['reader_ranks'],p['preserve_hilbert'])==(w,r,preserve)
            assert p['scheduled_aout']==1/30 and p['noutput']==p['expected_new_dumps']==1
            assert p['expected_backups']==0

        commands = []
        def submit(args):
            commands.append(args)
            return str(99+len(commands))
        ids = forward.dispatch('a'*40,'95',39,jobs,'98','b'*40,plan,root/'claim',submit)
        assert ids==dict(l='100',q='101',pair='102',forward='103',rar='104',resolution='105')
        assert all('--recovered-z39' in cmd and '--dependency=afterok:95' in cmd for cmd in commands[:2])
        assert commands[0][-4:-1] == ['92', 'l', '91']
        assert commands[1][-4:-1] == ['91', 'q', '92']
        assert '--dependency=afterok:95:100:101' in commands[2]
        assert commands[2][-6:]==['a'*40,'z29','98','b'*40,'100','101']
        assert '--dependency=afterok:95:102' in commands[3]
        assert commands[3][-6:]==['a'*40,'29','100','101','102','a'*40]
        assert '--job-name=rar-g451-rar-z29' in commands[4]
        assert '--dependency=afterok:95:102' in commands[4]
        assert commands[4][-4:]==[str(forward.TOOLS/'g451_rar_epoch.sbatch'),
                                  'a'*40,'102','a'*40]
        assert '--job-name=rar-g451-res-z29' in commands[5]
        assert '--dependency=afterok:95:102,afterany:104' in commands[5]
        assert commands[5][-7:]==[str(forward.TOOLS/'g451_resolution.sbatch'),
                                  'a'*40,'z29','102','101','a'*40,'104']
        assert not any(v.startswith(('--nodes','--exclusive','--nodelist')) for cmd in commands for v in cmd)
        # Exercise the existing fixed-rank continuation on the direct output
        # format, with example outputs from the two newly staged decks.
        first_births = {}
        for m, job in [('l','100'),('q','101')]:
            child = root/f'g451_z29_{m}_{job}'
            (root/m).rename(child)
            policy = dict(plan['models'][m]['policy'],namelist=str(child/'effective.nml'))
            save(child/'policy.json',policy)
            step = policy['start_step'] + (320 if m=='l' else 180)
            mock_output(child,6,m,step,1/30,policy['reader_ranks'])
            save(child/'overlap.json',{k:policy[k] for k in ('model','reader_ranks','writer_ranks','start_step')}
                 |dict(step=policy['start_step'],saved_aexp=1/40))
            assert restart.verify_output(child,m)==child/'output_00006/data_00006.h5'
            assert restart.interval(m,6,'same29')==(29,24,policy['reader_ranks'])
            first_births[m] = first_birth(m, paths[m], child, policy)
        fixed_root = root/'fixed_z39'
        fixed_root.mkdir()
        fixed_jobs = dict(l='192', q='191')
        fixed_paths = example(fixed_root, fixed_jobs, table, l_ranks=32)
        for m in ('l', 'q'):
            folder = fixed_paths[m]
            policy_file = folder/'policy.json'
            policy = forward.load(policy_file)
            policy.update(hydro_transport=transport)
            if m == 'q':
                shutil.copyfile(retry/'effective.nml', folder/'effective.nml')
                overlap_file = folder/'overlap.json'
                save(overlap_file, forward.load(overlap_file) | dict(hydro_transport=transport))
            else:
                text_file = folder/'effective.nml'
                edited = restart.edit_hydro_transport(text_file.read_text(), transport)
                edited = restart.replace(edited, 'ngridmax', 5000000, 0)
                edited = restart.replace(edited, 'npartmax', 32000000, 0)
                text_file.write_text(edited)
                policy.update(route='llf32', model='l', writer_ranks=8, reader_ranks=32,
                              input_number=4, output_number=5, nstepmax=1284)
                (folder/'ramses_final3d').symlink_to(BASE/'builds'/restart.LAYOUT['l'][0]/'source/bin/ramses_final3d')
                save(folder/'overlap.json', dict(model='l', step=772, saved_aexp=CHECKPOINT,
                                                 writer_ranks=8, reader_ranks=32))
            save(policy_file, policy)
            checkpoint = add_population(folder, m, 5, 0, pre_stellar=True)
            assert check_binary(folder, m) == checkpoint
        table['192.0']['MaxRSS'] = '6968364K'
        with chdir(fixed_root):
            fixed_plan = forward.plan_first(fixed_paths, fixed_jobs, table, BASE/'builds', ROOT)
        assert fixed_plan['mode'] == '--same-z39' and fixed_plan['target_z'] == 29
        assert all(row['policy']['preserve_hilbert'] for row in fixed_plan['models'].values())
        assert fixed_plan['models']['l']['resources']['requested_per_rank_gib'] == 10
        assert fixed_plan['models']['q']['resources']['requested_per_rank_gib'] == 6
        assert '--mem-per-cpu=10G' in forward.hydro_args('a'*40, '103', 39, fixed_jobs, 'l', fixed_plan)
        check_qumond_advance(fixed_root, fixed_paths, fixed_jobs, fixed_plan)

        # Exercise the final branch and confirm an analysis submission failure leaves
        # the simulation graph usable. All submissions here are in-memory fixtures.
        later_commands = []
        def reject_rar(args):
            later_commands.append(args)
            if str(forward.TOOLS/'g451_rar_epoch.sbatch') in args:
                raise subprocess.CalledProcessError(1,args)
            return str(199+len(later_commands))
        target = deepcopy(plan)
        target['mode'] = '--same-z24'
        for row in target['models'].values():
            row['policy']['input_number'] = 7
        later = forward.dispatch('a'*40,'195',24,dict(l='180',q='181'),'182','a'*40,
                                 target,root/'last',reject_rar)
        assert later==dict(l='200',q='201',pair='202',resolution='204',forward='205')
        failure = json.loads((root/'last'/'children.jsonl').read_text().splitlines()[-3])
        assert (failure['role'],failure['status'])==('rar','submission_failed')
        assert later_commands[2][-3:]==['180','181','00007']
        assert '--job-name=rar-g451-rar-z19' in later_commands[3]
        assert '--dependency=afterok:195:202' in later_commands[3]
        assert '--job-name=rar-g451-res-z19' in later_commands[4]
        assert '--dependency=afterok:195:202' in later_commands[4]
        assert later_commands[4][-4:]==['z19','202','201','a'*40]
        assert '--dependency=afterok:195:202,afterany:204' in later_commands[5]
        assert later_commands[5][-2:] == ['0', '204']
        assert all('--dependency=afterok:195' in cmd for cmd in later_commands[:2])
        # A verified z=19 pair can be continued after reviewing its stellar and gas outputs.
        late_commands = []
        def submit_late(args):
            late_commands.append(args)
            return str(299+len(late_commands))
        at_z19 = forward.dispatch('a'*40, '295', 24, dict(l='280', q='281'), '282', 'a'*40,
                                   target, root/'review_z19', submit_late)
        assert at_z19 == dict(l='300',q='301',pair='302',rar='303',resolution='304',forward='305')
        assert all('--same-z24' in cmd for cmd in late_commands[:2])
        assert '--dependency=afterok:295:302,afterany:303:304' in late_commands[5]
        assert late_commands[5][-9:] == [str(forward.TOOLS/'g451_forward.sbatch'),
                                          'a'*40,'19','300','301','302','a'*40,'303','304']
        z19_commands = late_commands.copy()
        late_commands.clear()
        target['mode'] = '--same-z19'
        for model, number in (('l', 8), ('q', 9)):
            target['models'][model]['policy']['input_number'] = number
        late = forward.dispatch('a'*40,'295',19,dict(l='280',q='281'),'282','a'*40,
                                target,root/'after_z19',submit_late)
        assert restart.interval('q',9,'same19') == (19,14,64)
        assert late == dict(l='300',q='301',pair='302',rar='303',resolution='304',forward='305')
        assert all('--same-z19' in cmd and '--dependency=afterok:295' in cmd for cmd in late_commands[:2])
        assert late_commands[2][-8:] == ['z14','282','a'*40,'300','301','280','281','00009']
        assert '--dependency=afterok:295:302,afterany:303' in late_commands[4]
        assert late_commands[4][-5:] == ['z14','302','301','a'*40,'303']
        assert '--dependency=afterok:295:302,afterany:303:304' in late_commands[5]
        assert late_commands[5][-9:] == [str(forward.TOOLS/'g451_forward.sbatch'),
                                          'a'*40,'14','300','301','302','a'*40,'303','304']
        # The pair and diagnostic commands accept both checkpoint sequences.
        z9_commands = []
        def submit_z9(args):
            z9_commands.append(args)
            return str(399 + len(z9_commands))
        target['mode'] = '--same-z14'
        for model, number in (('l', 9), ('q', 10)):
            target['models'][model]['policy']['input_number'] = number
        z9 = forward.dispatch('a'*40, '395', 14, dict(l='380', q='381'), '382', 'a'*40,
                              target, root/'after_z14', submit_z9)
        assert restart.interval('q', 10, 'same14') == (14, 9, 64)
        assert z9 == dict(l='400', q='401', pair='402', rar='403', resolution='404', forward='405')
        assert all('--same-z14' in cmd and '--dependency=afterok:395' in cmd for cmd in z9_commands[:2])
        assert z9_commands[2][-8:] == ['z9', '382', 'a'*40, '400', '401', '380', '381', '00010']
        assert '--job-name=rar-g451-rar-z9' in z9_commands[3]
        assert '--dependency=afterok:395:402,afterany:403' in z9_commands[4]
        assert z9_commands[4][-5:] == ['z9', '402', '401', 'a'*40, '403']
        assert '--dependency=afterok:395:402,afterany:403:404' in z9_commands[5]
        assert z9_commands[5][-9:] == [str(forward.TOOLS/'g451_forward.sbatch'),
                                      'a'*40, '9', '400', '401', '402', 'a'*40, '403', '404']

        z7_commands = []
        def submit_z7(args):
            z7_commands.append(args)
            return str(499 + len(z7_commands))

        target['mode'] = '--same-z9'
        for model, number in (('l', 10), ('q', 11)):
            target['models'][model]['policy']['input_number'] = number
        z7 = forward.dispatch('a'*40, '495', 9, dict(l='400', q='401'), '402', 'a'*40,
                              target, root/'after_z9', submit_z7)
        assert restart.interval('l', 10, 'same9') == (9, 7, 32)
        assert restart.interval('q', 11, 'same9') == (9, 7, 64)
        assert z7 == dict(l='500', q='501', pair='502', rar='503', resolution='504', forward='505')
        assert all('--same-z9' in cmd and '--dependency=afterok:495' in cmd for cmd in z7_commands[:2])
        assert z7_commands[2][-8:] == ['z7', '402', 'a'*40, '500', '501', '400', '401', '00011']
        assert '--job-name=rar-g451-rar-z7' in z7_commands[3]
        assert z7_commands[4][-5:] == ['z7', '502', '501', 'a'*40, '503']
        assert '--dependency=afterok:495:502,afterany:503:504' in z7_commands[5]
        assert z7_commands[5][-9:] == [str(forward.TOOLS/'g451_forward.sbatch'),
                                      'a'*40, '7', '500', '501', '502', 'a'*40, '503', '504']

        z4_commands = []
        def submit_z4(args):
            z4_commands.append(args)
            return str(599 + len(z4_commands))

        target['mode'] = '--same-z7'
        for model, number in (('l', 11), ('q', 12)):
            target['models'][model]['policy']['input_number'] = number
        z4 = forward.dispatch('a'*40, '505', 7, dict(l='500', q='501'), '502', 'a'*40,
                              target, root/'after_z7', submit_z4)
        assert restart.interval('l', 11, 'same7') == (7, 4, 32)
        assert restart.interval('q', 12, 'same7') == (7, 4, 64)
        assert z4 == dict(l='600', q='601', pair='602', rar='603', resolution='604', forward='605')
        assert all('--same-z7' in cmd and '--dependency=afterok:505' in cmd for cmd in z4_commands[:2])
        assert z4_commands[2][-8:] == ['z4', '502', 'a'*40, '600', '601', '500', '501', '00012']
        assert '--job-name=rar-g451-rar-z4' in z4_commands[3]
        assert z4_commands[4][-5:] == ['z4', '602', '601', 'a'*40, '603']
        assert z4_commands[5][-7:] == ['4', '600', '601', '602', 'a'*40, '603', '604']
        reviews = {}
        for z in forward.ROTATION_REVIEW_EPOCHS:
            fixture = root / f'review_at_z{z}'
            fixture.mkdir()
            reviews[str(z)] = check_rotation_review(fixture, z)
        print('PASS recovery decks, population checks and rotation-dependent continuation through z0')
        save(ROOT/'test.json',dict(verified_qumond_reuse=True,z39_deck=True,recovered_writer=64,writer_check=True,
                                  staged_after_z39=True,z29_output_headers=True,llf_recovery_template=True,
                                  example_commands=commands,analysis_failure_logged=True,
                                  same_rank_z39_mode=fixed_plan['mode'],
                                  same_rank_z39_l_mem_gib=fixed_plan['models']['l']['resources']['requested_per_rank_gib'],
                                  first_births=first_births,
                                  later_commands=later_commands,review_z19_commands=z19_commands,
                                  after_z19_commands=late_commands,after_z14_commands=z9_commands,
                                  after_z9_commands=z7_commands, after_z7_commands=z4_commands, rotation_review_examples=reviews,
                                  hydro_launched=False))


if __name__=='__main__':
    assert __debug__
    test()
