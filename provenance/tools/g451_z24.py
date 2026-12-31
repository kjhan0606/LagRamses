"""Continue G451 only after the matched z=29 measurement, using native HDF5 readers."""
from contextlib import chdir
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import g451_next as previous
from g451_next import BASE, TOOLS, read, require
from g451_budget import series, project
from g451_rank_epoch import digest, prepare, LAYOUT, check_state
from g451_resources import read_accounting
from g451_window import fits

ANALYSIS, RUNS = BASE/'analysis', BASE/'runs'
DIRECT, WINDOW = '1907973', '1907995'
PINS = {DIRECT: '1dccf920066ea50a08f8051ad42d9da8130e31dc',
        WINDOW: 'e2c5705f006a48f0c7d9f77488a3ec949e95d85a'}
TESTS = {'l': ('1897531', '1897532'), 'q': ('1897269', '1897270')}
GIB = {'l': 8, 'q': 6}
OPTS = ['sbatch', '--parsable', '--partition=normal', '--kill-on-invalid-dep=yes', '--no-requeue']


def save(name, data):
    text = json.dumps(data, indent=2, allow_nan=False)
    Path(name).write_text(text+'\n')
    print(text, flush=True)


def verify(root, marker, rev, *digests):
    require(not (root/'FAILED').exists() and (root/'COMPLETE').read_text().strip() == marker
            and (root/'revision.txt').read_text().strip() == rev, 'wrong parent '+str(root))
    subprocess.run(['sha256sum', '--strict', '--status', '-c', 'artifacts.sha256', *digests],
                   cwd=root, check=True)
    with open('parents.sha256', 'a') as stream:
        subprocess.run(['sha256sum', root/'COMPLETE', root/'revision.txt', root/'artifacts.sha256'],
                       stdout=stream, check=True)


def identify(owner, plan, ledger):
    """Check the Slurm argument vector for every job including the optional stop."""
    roles = (['mid'] if owner == WINDOW else []) + ['q', 'l', 'kin']
    require(set(plan['models']) == set(roles[:-1]), 'wrong z29 route')
    ids = {}
    for role, row in zip(roles, ledger, strict=True):
        job = row['id']
        require(re.fullmatch('[1-9][0-9]*', job) and job not in (*PINS, *ids.values()), 'invalid job')
        if role != 'kin':
            config = plan['models'][role]
            require((config['ranks'], config['GiB_per_rank']) in
                    ([(8, 16), (8, 32)] if role == 'l' else [(16, 20)]), 'unexpected z29 allocation')
            prefix = 'z34_q' if role == 'mid' else 'z29_'+role
            path = RUNS/f'g451_{prefix}_{job}'/'effective.nml'
            require(row['namelist'] == str(path), 'unrelated run')
        expected = previous.command(role, plan, PINS[owner], owner, ids)
        script = expected.index(PINS[owner])-1
        expected[script] = str(ANALYSIS/f'g451_next_{owner}'/'tools'/Path(expected[script]).name)
        require(expected == row['argv'], 'z29 job mismatch for '+role)
        ids[role] = job
    return dict(owner=owner, jobs=ids, q_number=7 if 'mid' in ids else 6)


def lineage():
    claim = ANALYSIS/'g451_direct_1907888_1804895'
    owner = (claim/'owner').read_text().strip()
    root = ANALYSIS/f'g451_next_{owner}'
    verify(root, 'G451_NEXT_SUBMITTED', PINS[owner], 'inputs.sha256', 'parents.sha256')
    if owner == DIRECT:
        verify(ANALYSIS/f'g451_next_{WINDOW}', 'G451_DIRECT_ALREADY_SUBMITTED', PINS[WINDOW],
               'inputs.sha256', 'parents.sha256')
    ledger = (root/'children.jsonl').read_text()
    require(ledger == (claim/'children.jsonl').read_text(), 'submitted job lists disagree')
    return identify(owner, read(root/'plan.json'), [json.loads(line) for line in ledger.splitlines()])


def ready(state, measured, m, z=29):
    check_state(state, m, z)
    for key in ('step', 'active_stars', 'sinks'):
        require(state[key] == measured[key], f'z{z} pair mismatch '+key)
    require(measured['births'] == state['cumulative_births'] and
            math.isclose(measured['aexp'], state['aexp'], rel_tol=1.e-11), f'z{z} epoch or births')


def paths_for_pair(graph):
    early = graph.get('route') == 'early'
    z = 39 if early else 29
    stage = f'z{z}'
    jobs = graph['jobs']
    pin = graph['pin'] if 'route' in graph else PINS[graph['owner']]
    pair = ANALYSIS/('g451_pair_update_'+jobs['kin'])
    verify(pair, 'G451_PAIR_VERIFIED '+stage, previous.PAIR_REV if early else pin, 'sources.sha256')
    report = read(pair/'report.json')
    require(report['stage'] == stage and report['scope'] == 'pair', 'expected '+stage+' pair')
    paths = {m: RUNS/f'g451_{stage}_{m}_{jobs[m]}' for m in ('l', 'q')}
    snapshots = [stage]
    for m, path in paths.items():
        verify(path, f'G451_Z{z}_VERIFIED '+m, pin, 'inputs.sha256', 'logs.sha256', 'checkpoint.sha256')
        ready(read(path/'summary.json'), report['models'][m], m, z)
        number = 5 if early else (6 if m == 'l' else graph['q_number'])
        snapshots.append(str(path/f'output_{number:05d}'/f'data_{number:05d}.h5'))
    require(snapshots == (pair/'snapshots.txt').read_text().split(), 'wrong '+stage+' files')
    return paths


def accounting(jobs):
    ids = {'1895771', *TESTS['l'], *TESTS['q'], *jobs}
    require(all(re.fullmatch('[1-9][0-9]*', j) for j in ids), 'invalid Slurm ID')
    with open('rss.psv', 'w') as f:
        subprocess.run(['sacct', '-P', '--units=K', '-j', ','.join(sorted(ids)), '-o',
                        'JobID,JobIDRaw,State,ExitCode,ElapsedRaw,AllocCPUS,NTasks,MaxRSS,ReqMem'],
                       stdout=f, check=True)
    return read_accounting('rss.psv')


def rss(table, job, ranks):
    main, step = table[job], table[job+'.0']
    for row in (main, step):
        require(row['State'] == 'COMPLETED' and row['ExitCode'] == '0:0' and
                int(row['AllocCPUS']) == ranks and int(row['ElapsedRaw']) > 0, 'incomplete run '+job)
    require(int(step['NTasks']) == ranks and step['MaxRSS'].endswith('K'), 'MPI accounting '+job)
    peak = int(step['MaxRSS'][:-1])/1024**2
    require(peak > 0, 'empty Slurm peak')
    return peak


def memory(table, m, job, state, baseline, *, ranked=False):
    low, high = TESTS[m]
    writer, reader = LAYOUT[m][2:4]
    before = rss(table, low, writer)
    after = rss(table, high, reader)
    latest = rss(table, job, reader if ranked else writer)
    # Scale the measured reader peak by the largest observed increase.
    growth = max(1., latest/(after if ranked else before), state['leaves']/baseline['leaves'],
                 state['checkpoint_bytes']/baseline['checkpoint_bytes'])
    # 1895771 failed the subsequent net momentum comparison. Its 64-task
    # MPI step completed and recorded a larger peak on the earlier input.
    # Use that observation for memory only. The native timing pair above
    # still requires successful jobs and successful measurements.
    floor = 0.
    if m == 'q':
        sample = table['1895771.0']
        require(sample['State'] == 'COMPLETED' and sample['ExitCode'] == '0:0' and
                int(sample['NTasks']) == reader and sample['MaxRSS'] == '4467756K',
                'unverified early QUMOND memory observation')
        floor = int(sample['MaxRSS'][:-1])/1024**2
    estimate = max(after*growth, floor)
    require(1.25*estimate <= GIB[m], 'reassess rank memory for '+m)
    return dict(tests=[low, high], test_writer_GiB=before, test_reader_GiB=after,
                latest_writer_GiB=latest, earlier_peak_GiB=floor, estimated_rank_GiB=estimate, reserve_factor=1.25,
                allocated_rank_GiB=GIB[m], reader_ranks=reader)

def forecast(past, m, factor):
    # Use full old-layout wall times. Do not assume a four-update speedup will persist.
    for i in range(1, len(past)):
        prev, current = past[i-1][0], past[i][0]
        require(prev['end_step'] == current['start_step'] and
                math.isclose(prev['a'], current['start_a'], rel_tol=1.e-11), 'discontinuous history')
        predicted = project(past[:i], m, current['a'])['longest_hours']
        factor = max(factor, current['elapsed_s']/3600/predicted)
    require(math.isclose(past[-1][0]['a'], 1/30, rel_tol=1.e-11), 'expected z29')
    result = project(past, m, 1/25, factor)
    require(fits(result, 1/25), 'review measured step and time budgets for '+m)
    return result


def plan_for(graph):
    ranked = graph.get('route') == 'follow'
    require('route' not in graph or (ranked and graph['q_number'] == 6), 'unexpected z29 route')
    paths = paths_for_pair(graph)
    jobs = graph['jobs']
    table = accounting([str(j) for j in previous.PARENTS.values()] +
                       [job for role, job in jobs.items() if role != 'kin'])
    budget = ANALYSIS/'g451_budget_1907935'
    verify(budget, 'G451_BUDGET_VERIFIED z29', '2b1ca8a8aed75dbe9aab59ff796ba6ab4c5e69dc',
           'parents.sha256')
    models = {}
    for m, parent in paths.items():
        num = graph['q_number'] if m == 'q' else 6
        other = paths['l' if m == 'q' else 'q']
        state = read(parent/'summary.json')
        peak = memory(table, m, jobs[m], state, read(Path(m+'_baseline.json')), ranked=ranked)
        old = str(previous.PARENTS[m])
        history = [(RUNS/f'g451_z39_{m}_{old}', 5, old)]
        if num == 7:
            mid = RUNS/('g451_z34_q_'+jobs['mid'])
            verify(mid, 'G451_Z34_VERIFIED q', PINS[graph['owner']], 'logs.sha256')
            history.append((mid, 6, jobs['mid']))
        history.append((parent, num, jobs[m]))
        rows = [series(root, m, n, table[j], ranked=ranked and n == 6) for root, n, j in history]
        prior = read(budget/'budget.json')['models'][m]['forecasts']['z29']
        projection = forecast(rows, m, prior['previous_max_ratio'])
        Path(m).mkdir()
        with chdir(m):
            shutil.copyfile(TOOLS/'zoom_hydro_runtime.sh', 'zoom_hydro_runtime.sh')
            policy = prepare(m, parent, read(other/'summary.json'), num, LAYOUT[m][3], BASE/'builds',
                             'follow' if ranked else 'standard')
            sha = digest(Path('effective.nml'))
        models[m] = dict(memory=peak, budget_at_previous_ranks=projection, effective_sha256=sha,
                         **policy)
    estimated = sum(p['estimated_dump_bytes'] for p in models.values())
    free = shutil.disk_usage(RUNS).free
    require(free > 2*estimated+8*1024**3, 'insufficient storage')
    return dict(models=models, estimated_pair_bytes=estimated, free_bytes=free)


def args_for(role, owner, revision, graph, ids, plan=None):
    prev = graph['jobs']
    early = graph.get('route') == 'early'
    stage = 'z29' if early else 'z24'
    name = 'rar-g451-'+stage+'-'+role
    required = [owner]
    if role == 'follow':
        require(early, 'unexpected follow-up')
        required.extend([ids['l'], ids['q'], ids['kin']])
        args = [str(TOOLS/'g451_z24.sbatch'), revision, 'follow', owner]
    elif role == 'plan':
        required.extend([prev['l'], prev['q'], prev['kin']])
        args = [str(TOOLS/'g451_z24.sbatch'), revision, 'plan', owner]
    elif role == 'kin':
        required.extend([ids['l'], ids['q']])
        pin = previous.PAIR_REV if early else (revision if 'route' in graph else PINS[graph['owner']])
        args = ['--time=00:30:00', '--mem=8G', str(TOOLS/'g451_pair_update.sbatch'),
                revision, stage, prev['kin'], pin, ids['l'], ids['q']]
        if not early:
            args.extend([prev['l'], prev['q'], format(graph['q_number'], '05d')])
    else:
        partner = 'q' if role == 'l' else 'l'
        mode = {None:'--from-z29', 'early':'--ranked-z39', 'follow':'--ranked-z29'}[graph.get('route')]
        args = ['--ntasks='+str(LAYOUT[role][3]), f'--mem-per-cpu={GIB[role]}G',
                '--time=46:00:00', str(TOOLS/'g451_resume.sbatch'), revision,
                'g451', mode, prev[role], role, prev[partner], plan['models'][role]['effective_sha256']]
    return OPTS+['--job-name='+name, '--dependency=afterok:'+':'.join(required)]+args

def no_duplicate(owner, queue, runs):
    for line in queue.splitlines():
        if line.split()[0] != owner:
            require(not re.search(r'rar-g451-z24-(?:arm|plan|l|q|kin)\b|g451_resume.sbatch .*--from-z29', line),
                    'existing z24 submission')
    require(not any(runs.glob('g451_z24_[lq]_*')), 'existing z24 directory')


def dispatch(owner, revision, graph, claim, submit, plan=None):
    # All jobs wait for this controller, so partial submission cannot start hydro.
    claim.mkdir()
    (claim/'owner').write_text(owner+'\n')
    ids = {}
    roles = ['plan'] if plan is None else ['q', 'l', 'kin']
    stage = 'z24'
    if graph.get('route') == 'early':
        roles.append('follow')
        stage = 'z29'
    for role in roles:
        argv = args_for(role, owner, revision, graph, ids, plan)
        job = submit(argv).strip()
        require(re.fullmatch('[1-9][0-9]*', job) and job not in (owner, *graph['jobs'].values(), *ids.values()),
                'unconfirmed child job')
        ids[role] = job
        item = dict(role=role, id=job, argv=argv)
        if role in ('l', 'q'):
            item['namelist'] = str(RUNS/f'g451_{stage}_{role}_{job}'/'effective.nml')
        with (claim/'children.jsonl').open('a') as stream:
            stream.write(json.dumps(item)+'\n')
        print(json.dumps(item), flush=True)
    return ids


def main(revision, mode, parent):
    owner = os.environ['SLURM_JOB_ID']
    require(owner.isdigit() and parent.isdigit() and mode in ('arm', 'plan') and
            re.fullmatch('[a-f0-9]{40}', revision), 'invalid arguments')
    root = ANALYSIS/f'g451_z24_{parent}'
    verify(root, 'G451_Z24_TEST_VERIFIED' if mode == 'arm' else 'G451_Z24_ARMED',
           revision, 'inputs.sha256', 'parents.sha256')
    graph = lineage()
    save('graph.json', graph)
    plan = None
    if mode == 'plan':
        expected = args_for('plan', parent, revision, graph, {})
        expected[expected.index(revision)-1] = str(root/'tools/g451_z24.sbatch')
        require(graph == read(root/'graph.json') and
                read(root/'children.jsonl') == dict(role='plan', id=owner, argv=expected),
                'unrelated submission')
        plan = plan_for(graph)
        save('plan.json', plan)
    queue = subprocess.check_output(['squeue', '-h', '-u', os.environ['USER'], '-o', '%i %j %o'], text=True)
    no_duplicate(owner, queue, RUNS)
    env = {k:v for k,v in os.environ.items() if not k.startswith(('SLURM_', 'SLURMD_', 'SBATCH_'))}

    def submit(args):
        return subprocess.check_output(args, text=True, env=env)

    claim = ANALYSIS/f'g451_z24_{mode}_{DIRECT}_{WINDOW}'
    ids = dispatch(owner, revision, graph, claim, submit, plan)
    shutil.copyfile(claim/'children.jsonl', 'children.jsonl')
    for role, job in ids.items():
        name = {'plan': 'z24', 'kin': 'pair_update'}.get(role, 'resume')
        stored = subprocess.check_output(['scontrol', 'write', 'batch_script', job, '-'])
        require(stored == (TOOLS/f'g451_{name}.sbatch').read_bytes(), 'Slurm script mismatch')


if __name__ == '__main__':
    assert not sys.flags.optimize
    main(*sys.argv[1:])
