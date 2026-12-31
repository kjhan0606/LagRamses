"""Exercise the recovered G451 restart and its Slurm graph without evolving gas."""
from contextlib import chdir
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

import h5py

import g451_forward as forward
import g451_rank_epoch as restart
from g451_resources import read_accounting
from g451_writer import check
from g451_z39_q64 import preflight as stage_q64
from test_g451_rank_epoch import mock_output, save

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


def example(root, jobs, table):
    paths = {}
    for model, sample, step0, step1, ranks, dt in (
        ('l','1804770',772,1020,8,219),('q','1897270',621,779,64,122)):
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


def test():
    with TemporaryDirectory(dir=ROOT) as key, chdir(key):
        root = Path(key)
        actual = root/'actual'
        actual.mkdir()
        with chdir(actual):
            stage_q64()
            assert Path('effective.nml').read_bytes()==(ROOT/'q_control.nml').read_bytes()

        table = read_accounting(ROOT/'rss_test.psv')
        jobs = dict(l='1804895',q='91')
        paths = example(root,jobs,table)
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

        plan = forward.plan_first(paths,jobs,table,BASE/'builds',ROOT)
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
        assert ids==dict(l='100',q='101',pair='102',forward='103')
        assert all('--recovered-z39' in cmd and '--dependency=afterok:95' in cmd for cmd in commands[:2])
        assert '--dependency=afterok:95:100:101' in commands[2]
        assert commands[2][-6:]==['a'*40,'z29','98','b'*40,'100','101']
        assert '--dependency=afterok:95:102' in commands[3]
        assert commands[3][-6:]==['a'*40,'29','100','101','102','a'*40]
        assert not any(v.startswith(('--nodes','--exclusive','--nodelist')) for cmd in commands for v in cmd)
        # Exercise the existing fixed-rank continuation on the direct output
        # format, with example outputs from the two newly staged decks.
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
        print('PASS real output-4 deck, 64-rank writer check, next decks and four Slurm commands')
        save(ROOT/'test.json',dict(z39_deck=True,recovered_writer=64,writer_check=True,
                                  staged_after_z39=True,z29_output_headers=True,
                                  example_commands=commands, hydro_launched=False))


if __name__=='__main__':
    assert __debug__
    test()
