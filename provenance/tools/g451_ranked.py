"""Move the G451 native restart to z=39, with the original schedule on standby."""
from contextlib import chdir
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import g451_z24 as z
from g451_next import read, require, assess, PARENTS, RUNTIME, L_BINARY, REFERENCE
from g451_rank_epoch import digest, LAYOUT, prepare, restore_limits
from g451_window import fits

START = dict(route='early', pin='0f94734c98e34b804c43d216366280fd8039a6d2',
             jobs=dict(l='1804895', q='1907888', kin='1907934'), q_number=5)
FALLBACK = {'1907973': 'rar-g451-next', '1907995': 'rar-g451-window',
            '1898584': 'rar-g451-z24-arm-6G'}


def projected_cost(m, estimates, trials):
    """Keep the full startup and tail, and discount the measured time saving by half."""
    low, high = trials
    require([t['ranks'] for t in trials] == list(LAYOUT[m][2:4]), 'timing ranks')
    require(all(len(t['seconds']) == 4 and all(0 < s < 3600 for s in t['seconds']) for t in trials),
            'missing full-box trial')
    ratio = max(high['seconds'][1:])/min(low['seconds'][1:])
    require(0 < ratio < 1, 'no measured reduction')
    # The rank change does not buy any extra physical steps or reduce the stress factor.
    points, stress, steps = [], [], []
    for row in estimates:
        fits(row, 1/30)  # independently validate the old limit decision
        overhead = row['startup_and_tail_s']
        require(overhead > 0, 'missing restart cost')
        for w in row['windows'].values():
            n, dt = w['steps'], w['step_s']
            require(0 < n <= 512 and dt > 0 and
                    math.isclose(3600*w['hours'], overhead+(n-1)*dt, rel_tol=1.e-10),
                    'step count or projected cost')
            steps.append(n)
            points.append((overhead + (n-1)*max(dt*ratio, max(high['seconds'][1:])))/3600)
            slower = max((1+ratio)*dt/2, max(high['seconds'][1:]))
            stress.append((overhead + (n-1)*slower)*row['previous_max_ratio']/3600)
    require(max(stress) < 46, 'ranked wall time exceeds the partition limit')
    return dict(parent_hours=max(r['longest_hours'] for r in estimates), trial_step_ratio=ratio,
                projected_hours=max(points), stress_hours=max(stress), maximum_steps=max(steps),
                extra_queue_hours_before_break_even=min(r['longest_hours'] for r in estimates)-max(points))


def first_plan(paths, table, budget, resources, mass, costs):
    require(costs['mode'] == 'z29' and costs['wall_limit_s'] == 46*3600, 'unexpected limit')
    models = {}
    for m, path in paths.items():
        state = read(path/'summary.json')
        other = paths['q' if m == 'l' else 'l']
        require(state == read(mass/'z39'/m/'summary.json'), 'independent mass census differs')
        require(digest(path/'ramses_final3d') == (L_BINARY if m == 'l' else REFERENCE)
                and digest(path/'zoom_hydro_runtime.sh') == RUNTIME, 'parent build or runtime changed')
        peak = z.memory(table, m, str(PARENTS[m]), state, read(Path(m+'_baseline.json')))
        forecasts = (costs['models'][m]['forecasts']['z29'], resources[m]['forecasts']['z39_to_z29'])
        clocks = [read(Path(f'history{i}.json')) for i in LAYOUT[m][2:4]]
        projection = projected_cost(m, forecasts, clocks)
        require(projection['extra_queue_hours_before_break_even'] > 0, 'no projected time saving')
        Path(m).mkdir()
        with chdir(m):
            shutil.copyfile(z.TOOLS/'zoom_hydro_runtime.sh', 'zoom_hydro_runtime.sh')
            policy = prepare(m, path, read(other/'summary.json'), 5, LAYOUT[m][3], z.BASE/'builds', 'early')
            deck = Path('effective.nml')
            sha = digest(deck)
            control = restore_limits(deck.read_text()) if m == 'l' else deck.read_text()
        # Require the independently generated deck, including every physics switch.
        require(control == (budget/m/'effective.nml').read_text(), 'different budget deck')
        # If the old 16-rank prediction misses the limit, require the original
        # two-part schedule to be viable independently of the projected saving.
        split = m == 'q' and not all(fits(row, 1/30) for row in forecasts)
        assess(m, state, read(path/'policy.json'), (path/'effective.nml').read_text(),
               policy, control, costs['models'][m], resources[m], split)
        models[m] = dict(memory=peak, budget=projection, effective_sha256=sha, **policy)
    size = sum(row['estimated_dump_bytes'] for row in models.values())
    free = shutil.disk_usage(z.RUNS).free
    require(size == costs['dump_pair_bytes'] and free > 2*size+8*1024**3, 'storage or size estimate')
    return dict(models=models, estimated_pair_bytes=size, free_bytes=free)


def early():
    paths = z.paths_for_pair(START)
    budget = z.ANALYSIS/'g451_budget_1907935'
    resources = z.ANALYSIS/'g451_resources_1907936'
    mass = z.ANALYSIS/'zoom_mass_history_1907933'
    z.verify(budget, 'G451_BUDGET_VERIFIED z29', '2b1ca8a8aed75dbe9aab59ff796ba6ab4c5e69dc',
             'parents.sha256')
    z.verify(resources, 'G451_RESOURCES_VERIFIED z39','2b1ca8a8aed75dbe9aab59ff796ba6ab4c5e69dc',
             'parents.sha256')
    z.verify(mass, 'g451_z39 MASS_HISTORY_VERIFIED', '2b1ca8a8aed75dbe9aab59ff796ba6ab4c5e69dc',
             'parents.sha256')
    table = z.accounting([str(i) for i in PARENTS.values()])
    return first_plan(paths, table, budget, read(resources/'resources.json'), mass, read(budget/'budget.json'))


def follow_graph(root, revision, parent, owner):
    require(read(root/'graph.json') == START, 'wrong starting graph')
    plan = read(root/'plan.json')
    ledger = (root/'children.jsonl').read_text()
    claim = root.parent/'g451_ranked_early_1907888_1804895'
    require((claim/'owner').read_text().strip() == parent and (claim/'children.jsonl').read_text() == ledger,
            'different G451 claim')
    jobs = {}
    for role, line in zip(('q','l','kin','follow'), ledger.splitlines(), strict=True):
        entry = json.loads(line)
        job = entry['id']
        require(re.fullmatch('[1-9][0-9]*', job) and job not in (parent,*jobs.values(),*START['jobs'].values()),
                'invalid child ID')
        args = z.args_for(role, parent, revision, START, jobs, plan)
        index = args.index(revision)-1
        args[index] = str(root/'tools'/Path(args[index]).name)
        expected = dict(role=role, id=job, argv=args)
        if role in ('l','q'):
            expected['namelist'] = str(z.RUNS/f'g451_z29_{role}_{job}'/'effective.nml')
        require(entry == expected, 'different scheduler arguments for '+role)
        jobs[role] = job
    require(jobs.pop('follow') == owner, 'wrong continuation ID')
    return dict(route='follow', pin=revision, jobs=jobs, q_number=6)


def check_queue(owner, mode, listing):
    """Require the old controllers to be conditional before admitting any new jobs."""
    rows = {}
    for line in listing.splitlines():
        job, name, state, dep, cmd = line.split('|', 4)
        require(job not in rows, 'ambiguous job listing')
        rows[job] = name, state, dep, cmd
    require(owner in rows and rows[owner][1] == 'RUNNING', 'scheduler does not see this controller')
    if mode == 'early':
        for job, expected in FALLBACK.items():
            name, state, dep, _ = rows[job]
            require(name == expected and state == 'PENDING'
                    and 'afternotok:'+owner in re.sub(r'\([^)]*\)', '', dep).split(','),
                    'old scheduler is not on standby')
    for job,(name, state, dep, cmd) in rows.items():
        if job == owner or (mode == 'early' and job in FALLBACK):
            continue
        require(not re.search(r'rar-g451-(?:z(?:19|24|29|34)-|rank-early|next\b|window\b)',name)
                and not re.search(r'g451_resume\.sbatch .*--(?:same-z|ranked-z|from-z(?:29|39)|to-z34)',cmd),
                'another continuation is queued')


def main(revision, mode, parent):
    owner = os.environ['SLURM_JOB_ID']
    require(owner.isdigit() and parent.isdigit() and mode in ('early','follow') and
            re.fullmatch('[a-f0-9]{40}',revision), 'invalid controller identity')
    root = z.ANALYSIS/f'g451_ranked_{parent}'
    z.verify(root, 'G451_RANKED_TEST_VERIFIED' if mode == 'early' else 'G451_RANKED_EARLY_SUBMITTED',
             revision, 'inputs.sha256', 'parents.sha256')
    graph = START if mode == 'early' else follow_graph(root, revision, parent, owner)
    z.save('graph.json',graph)
    plan = early() if mode == 'early' else z.plan_for(graph)
    z.save('plan.json',plan)
    listing = subprocess.check_output(['squeue','-h','-u',os.environ['USER'],'-o','%i|%j|%T|%E|%o'],text=True)
    check_queue(owner, mode, listing)
    targets = ('29','34','24') if mode == 'early' else ('24',)
    for target in targets:
        require(not any(z.RUNS.glob(f'g451_z{target}_[lq]_*')), 'output directory already exists')
    require(not (z.ANALYSIS/'g451_direct_1907888_1804895').exists(), 'old scheduler already submitted')
    env = {k:v for k,v in os.environ.items() if not k.startswith(('SLURM_','SLURMD_','SBATCH_'))}
    def submit(args):
        return subprocess.check_output(args, text=True, env=env)
    claim = z.ANALYSIS/f'g451_ranked_{mode}_1907888_1804895'
    ids = z.dispatch(owner, revision, graph, claim, submit, plan)
    shutil.copyfile(claim/'children.jsonl','children.jsonl')
    for role, job in ids.items():
        name = {'follow':'z24', 'kin':'pair_update'}.get(role,'resume')
        stored = subprocess.check_output(['scontrol','write','batch_script',job,'-'])
        require(stored == (z.TOOLS/f'g451_{name}.sbatch').read_bytes(), 'stored script mismatch')


if __name__ == '__main__':
    assert not sys.flags.optimize
    main(*sys.argv[1:])
