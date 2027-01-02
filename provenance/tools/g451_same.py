"""Preflight for the next matched G451 outputs on the current high-rank layouts."""
from contextlib import chdir
import hashlib
import json
from pathlib import Path
import shutil
import sys

from g451_budget import project, series
from g451_population import require
from g451_rank_epoch import FIXED_EPOCHS, LAYOUT, fixed_memory_gib, prepare, step_limit, workspace
from g451_resources import read_accounting


def read(file):
    return json.loads(file.read_text())


def budget(folder, model, number, table, job, target, *, maximum_steps=512):
    ranks = LAYOUT[model][3]
    policy = read(folder/'policy.json')
    transport = policy.get('hydro_transport', 'hllc_minmod')
    memory = fixed_memory_gib(model, transport)
    main, step = table[job], table[job+'.0']
    for item in (main, step):
        require(item['State'] == 'COMPLETED' and item['ExitCode'] == '0:0' and
                int(item['AllocCPUS']) == ranks and int(item['ElapsedRaw']) > 0, 'incomplete parent')
    require(main['JobIDRaw'] == job and int(step['NTasks']) == ranks and step['MaxRSS'].endswith('K'),
            'unexpected MPI accounting')
    measured = series(folder, model, number, main, fixed_parent=True)
    latest = project([measured], model, target, step_limit=maximum_steps)
    peak = int(step['MaxRSS'][:-1])/1024**2
    require(peak > 0, 'missing per-rank memory')
    # Charge only new slots, using the same allowances as the L13 restart.
    # The measured peak already includes the existing allocation.
    extra = 0.
    if target >= 1/25 and 'sink_capacity' not in policy:
        enlarged = workspace(model, 'same29')
        extra = (enlarged['sink_capacity'] - 8)*8192
        if model == 'q':
            extra += (enlarged['particle_total'] - 4194304)//ranks * 256
        extra /= 1024**3
    fits_memory = peak*1.25 + extra <= memory
    return dict(last_job=job, ranks=ranks, previous_rank_peak_gib=peak, requested_per_rank_gib=memory,
                workspace_gib_per_rank=extra, memory_headroom_ok=fits_memory, full_window_estimate=latest,
                last_interval=measured[0], fits=latest['below_limits'] and fits_memory)


def stage(parents, jobs, z, table, builds, runtime):
    route = 'same'+str(z)
    require(route in FIXED_EPOCHS, 'source redshift')
    _, target_z, _ = FIXED_EPOCHS[route]
    target = 1/(1+target_z)
    rows = {}
    for model, other in (('l','q'),('q','l')):
        parent, peer = parents[model], parents[other]
        number = read(parent/'policy.json')['output_number']
        estimate = budget(parent, model, number, table, jobs[model], target,
                          maximum_steps=step_limit(route, model))
        Path(model).mkdir()
        with chdir(model):
            shutil.copyfile(runtime, 'zoom_hydro_runtime.sh')
            partner = read(peer/'summary.json')
            policy = prepare(model, parent, partner, number, LAYOUT[model][3], builds, route, peer=peer)
            require(policy['scheduled_aout'] == target and policy['preserve_hilbert'], 'wrong clock or domains')
            sha = hashlib.sha256(Path('effective.nml').read_bytes()).hexdigest()
        rows[model] = dict(policy=policy, effective_sha256=sha, resources=estimate)
    require(rows['l']['policy']['population'] == rows['q']['policy']['population'], 'parent pair changed')
    return dict(source_z=z, target_z=target_z, mode='--same-z'+str(z), models=rows, submitted=False,
                fits=all(row['resources']['fits'] for row in rows.values()),
                note='Based on the last four and twelve full steps. Queue time and future refinement are unknown.')


if __name__ == '__main__':
    assert not sys.flags.optimize
    z, l, q, pair = sys.argv[1:]
    runs = Path('/gpfs/kjhan/RAR_QUMOND/runs')
    jobs = dict(l=l,q=q)
    parents = {m:runs/f'g451_z{z}_{m}_{job}' for m,job in jobs.items()}
    sample = Path(pair)
    report = read(sample/'report.json')
    require(report['stage'] == 'z'+z and report['scope'] == 'pair', 'wrong paired measurement')
    paths = ['z'+z]
    for m, folder in parents.items():
        n = read(folder/'policy.json')['output_number']
        paths.append(str(folder/f'output_{n:05d}'/f'data_{n:05d}.h5'))
        row = report['models'][m]
        state = read(folder/'summary.json')
        for k in ('step','active_stars','sinks'):
            require(row[k] == state[k], 'wrong parent '+k)
        require(row['births'] == state['cumulative_births'], 'wrong birth counter')
    require((sample/'snapshots.txt').read_text().split() == paths, 'different parent paths')
    result = stage(parents, jobs, int(z), read_accounting('rss.psv'), runs.parent/'builds',
                   Path('zoom_hydro_runtime.sh').resolve())
    print(json.dumps(result, indent=2, allow_nan=False))
