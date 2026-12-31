"""Exercise both matched epochs with simulated parent metadata and no submissions."""
from contextlib import chdir
from copy import deepcopy
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import g451_ranked as app
from g451_ranked import z
from g451_rank_epoch import LAYOUT
from test_g451_rank_epoch import mock_output, save
from test_g451_z24 import refuse

ROOT = Path.cwd()
REV = 'a'*40


def controls():
    standby = '\n'.join(f'{j}|{name}|PENDING|afterok:123(unfulfilled),afternotok:90(unfulfilled)|script'
                        for j, name in app.FALLBACK.items())
    owner = '90|rar-g451-rank-early|RUNNING|(null)|script'
    listing = owner+'\n'+standby
    app.check_queue('90', 'early', listing)
    refuse(app.check_queue, '90', 'early', listing.replace('afternotok:90', 'afterok:90', 1))
    refuse(app.check_queue, '90', 'early', listing+'\n91|rar-g451-z29-q|PENDING|(null)|script')
    refuse(app.check_queue, '90', 'early', listing+'\n91|rar-g451-z19-q|PENDING|(null)|script')
    refuse(app.check_queue, '90', 'early', listing+'\n91|other|RUNNING|(null)|g451_resume.sbatch abc --same-z29')
    refuse(app.check_queue, '90', 'early', listing.replace('PENDING','RUNNING',1))
    app.check_queue('94', 'follow', '94|rar-g451-z29-follow|RUNNING|(null)|script')
    refuse(app.check_queue, '94', 'follow', '94|rar-g451-z29-follow|RUNNING|(null)|script\n'+standby)


def stamps(path, m, num, policy, job, bill, dt):
    state = z.read(path/'summary.json')
    n = state['step']-policy['start_step']
    key = 'after_cooling' if m == 'l' else 'after_native_birth'
    with (path/'rank_0.log').open('x') as stream:
        for i in range(1,n+1):
            a = policy['start_aexp']+(state['aexp']-policy['start_aexp'])*i/n
            print('RAR_GLOBAL_INVENTORY_V1'+key, policy['start_step']+i-1, a, file=stream)
            print('Total running time:', dt*i+45, 's', file=stream)
    info = path/f'output_{num:05}/info_{num:05}.txt'
    info.write_text(f"ncpu={bill['AllocCPUS']}\nnstep_coarse={state['step']}\naexp={state['aexp']}\n"
                    "omega_m=0.0493017\nomega_k=0\nomega_l=0.9506983\n")
    bill.update(JobIDRaw=job, ElapsedRaw=str(dt*n+110))


def run(root):
    table = z.read_accounting(ROOT/'rss.psv')
    resources = z.read(ROOT/'history.json')
    budget = root/'analysis/g451_budget_1907935'
    costs = dict(mode='z29', models={}, dump_pair_bytes=0, wall_limit_s=46*3600)
    mass = root/'mass'
    originals = {}
    for m, sample in [('l','1804770'),('q','1804835')]:
        job = app.START['jobs'][m]
        for suf in ('','.0'):
            table[job+suf] = dict(table[sample+suf])
        start, end = (690,905) if m == 'l' else (621,779)
        path = root/f'g451_z39_{m}_{job}'
        path.mkdir()
        originals[m] = path
        mock_output(path,5,m,end,1/40)
        prior = 'extend_l_1804770' if m == 'l' else 'step621_q_1804835'
        (path/'ramses_final3d').symlink_to(z.RUNS/f'g451_{prior}/ramses_final3d')
        shutil.copyfile(z.TOOLS/'zoom_hydro_runtime.sh', path/'zoom_hydro_runtime.sh')
        control = (z.previous.DECKS/f'{m}_control.nml').read_text()
        (path/'effective.nml').write_text(control)
        policy = dict(start_step=start, start_aexp=0.020007157295233967, noutput=1,
                      scheduled_aout=1/40, periodic_steps=10**9, expected_new_dumps=1, expected_backups=0)
        save(path/'policy.json', policy)
        state = z.read(path/'summary.json')
        state['leaves'] = resources[m]['latest']['leaves']
        resources[m]['latest'] = state
        save(path/'summary.json',state)
        stamps(path,m,5,policy,job,table[job],220 if m == 'l' else 450)
        (mass/'z39'/m).mkdir(parents=True)
        save(mass/'z39'/m/'summary.json',state)
        seg = dict(job=int(job),end_step=end,bytes=state['checkpoint_bytes'])
        costs['models'][m] = dict(segments=[seg], forecasts={'z29':resources[m]['forecasts']['z39_to_z29']})
        costs['dump_pair_bytes'] += seg['bytes']
        (budget/m).mkdir(parents=True)
        deck = control.replace('nrestart=4\n','nrestart=5\n').replace(
            f'nstepmax={start+512}\n', f'nstepmax={end+512}\n').replace(
            f'aout={1/40:.17g}\n', f'aout={1/30:.17g}\n')
        (budget/m/'effective.nml').write_text(deck)
    save(budget/'budget.json',costs)
    for name in ('l_baseline.json','q_baseline.json','history8.json','history32.json','history16.json',
                 'history64.json'):
        shutil.copyfile(ROOT/name,root/name)
    early = root/'analysis/g451_ranked_90'
    early.mkdir()
    with chdir(root):
        first = app.first_plan(originals,table,budget,resources,mass,costs)
        trials = [z.read(Path(f'history{i}.json')) for i in (16,64)]
        over = deepcopy(costs['models']['q']['forecasts']['z29'])
        over.update(previous_max_ratio=100.,stress_hours=100.*over['longest_hours'],below_limits=False)
        refuse(app.projected_cost,'q',[over],trials)
        refuse(app.projected_cost,'q',[over],trials[::-1])
        save(early/'graph.json',app.START)
        save(early/'plan.json',first)
        claim = root/'analysis/g451_ranked_early_1907888_1804895'
        it = iter(range(91,95))
        with patch.object(z, 'TOOLS', early/'tools'):
            jobs = z.dispatch('90',REV,app.START,claim,lambda argv:str(next(it)), first)
        assert jobs == dict(q='91',l='92',kin='93',follow='94')
        shutil.copyfile(claim/'children.jsonl',early/'children.jsonl')
        graph = app.follow_graph(early,REV,'90','94')
        refuse(app.follow_graph,early,REV,'90','95')
        rows = [json.loads(s) for s in (early/'children.jsonl').read_text().splitlines()]
        assert '--dependency=afterok:90:92:91:93' in rows[3]['argv']
        assert rows[2]['argv'][-6:] == [REV,'z29','1907934',z.previous.PAIR_REV,'92','91']
        assert '--dependency=afterok:90:92:91' in rows[2]['argv']
        for row in rows:
            assert not any(x.startswith(('--nodes','--exclusive','--nodelist')) for x in row['argv'])
        follow_paths = {}
        for row in rows[:2]:
            m = row['role']
            job = jobs[m]
            n = LAYOUT[m][3]
            assert '--ranked-z39' in row['argv'] and '--dependency=afterok:90' in row['argv']
            assert f'--ntasks={n}' in row['argv'] and f'--mem-per-cpu={z.GIB[m]}G' in row['argv']
            assert row['argv'][-1] == z.digest(root/m/'effective.nml')
            path = root/f'g451_z29_{m}_{job}'
            follow_paths[m] = path
            (root/m).rename(path)
            p = dict(first['models'][m],namelist=str(path/'effective.nml'))
            save(path/'policy.json',p)
            save(path/'overlap.json',dict(model=m,step=p['start_step'],writer_ranks=n//4,
                                          reader_ranks=n,saved_aexp=1/40))
            mock_output(path,6,m,p['start_step']+(320 if m=='l' else 180),1/30,n)
            state = z.read(path/'summary.json')
            state['leaves'] = resources[m]['latest']['leaves']
            save(path/'summary.json',state)
            for suf in ('','.0'):
                table[job+suf] = dict(table[z.TESTS[m][1]+suf])
            stamps(path,m,6,p,job,table[job],73 if m == 'l' else 121)
            refuse(z.series,path,m,6,table[job])
        with patch.object(z, 'paths_for_pair',return_value=follow_paths), \
             patch.object(z,'accounting',return_value=table), patch.object(z,'verify'), \
             patch.object(z,'RUNS',root), patch.object(z,'ANALYSIS',root/'analysis'):
            second = z.plan_for(graph)
        commands = []
        def fake(argv):
            commands.append(argv)
            return str(94+len(commands))
        z.dispatch('94', REV, graph, root/'final', fake, second)
        for m, cmd in zip(('q','l'),commands[:2],strict=True):
            assert '--ranked-z29' in cmd and '--dependency=afterok:94' in cmd
            assert second['models'][m]['preserve_hilbert']
            assert second['models'][m]['writer_ranks'] == second['models'][m]['reader_ranks'] == LAYOUT[m][3]
        assert commands[2][-9:] == [REV,'z24','93',REV,'96','95','92','91','00006']
        assert '--dependency=afterok:94:96:95' in commands[2]
        return dict(example_headers_and_submission=True, hydro_launched=False,
                    rates_from_earlier_epochs={m:first['models'][m]['budget'] for m in ('l','q')},
                    checked_chains=['8-32-32','16-64-64'], fallback_and_duplicate_checks=True,
                    z29_args=[r['argv'] for r in rows], z24_args=commands)


if __name__ == '__main__':
    assert not sys.flags.optimize
    controls()
    with TemporaryDirectory(dir=ROOT) as path:
        save(ROOT/'ranked.json',run(Path(path)))
