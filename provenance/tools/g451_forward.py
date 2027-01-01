"""Continue the verified G451 pair at matched expansion factors."""
from contextlib import chdir
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

import g451_rank_epoch as restart
import g451_same as same
import g451_z24 as scheduler
from g451_budget import project, series
from g451_l13_history import axis_depends_on_one_star
from g451_next import L_BINARY, require
from g451_ranked import projected_cost
from g451_rotation_extent import rotation_candidates, stellar_resolution
from g451_window import fits

BASE = Path('/gpfs/kjhan/RAR_QUMOND')
RUNS = BASE/'runs'
ANALYSIS = BASE/'analysis'
TOOLS = Path(__file__).resolve().parent
TARGETS = {39: 29, **{source: target for source, target, _ in restart.FIXED_EPOCHS.values()}}
ROTATION_REVIEW_EPOCHS = (19, 14, 9, 7, 4, 3, 2, 1, 0)


def load(path):
    return json.loads(Path(path).read_text())


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')


def pair_paths(z, jobs, pair, pair_revision, mass):
    previous = ANALYSIS/f"g451_pair_update_{pair}"
    scheduler.verify(previous, f'G451_PAIR_VERIFIED z{z}', pair_revision, 'sources.sha256')
    report = load(previous/'report.json')
    require(report['stage']==f'z{z}' and report['scope']=='pair', 'expected a matched pair')
    paths = {m:RUNS/f'g451_z{z}_{m}_{job}' for m, job in jobs.items()}
    output = [f'z{z}']
    for m, path in paths.items():
        revision = (path/'revision.txt').read_text().strip()
        require(re.fullmatch('[a-f0-9]{40}',revision), 'invalid parent revision')
        # Inputs include the checkpoint used by the preceding integration.
        # The current snapshot is checked independently by checkpoint.sha256.
        scheduler.verify(path, f'G451_Z{z}_VERIFIED {m}', revision,
                         'inputs.sha256', 'logs.sha256', 'checkpoint.sha256')
        state = load(path/'summary.json')
        measured = report['models'][m]
        for key in ('step','active_stars','sinks'):
            require(state[key]==measured[key], 'mismatched population or step')
        require(measured['births']==state['cumulative_births'] and
                math.isclose(state['aexp'],1/(z+1),rel_tol=1.e-11) and
                math.isclose(state['aexp'],measured['aexp'],rel_tol=1.e-11), 'wrong paired epoch')
        if z==39:
            root = ANALYSIS/f'zoom_mass_history_{mass}'
            if m=='l':
                scheduler.verify(root, 'g451_z39 MASS_HISTORY_VERIFIED', pair_revision,'parents.sha256')
            require(state == load(root/'z39'/m/'summary.json'), 'independent mass census differs')
            if m=='q':
                data = restart.verify_recovered_q39(path)
            elif load(path/'policy.json').get('route') == 'llf32':
                data = restart.verify_l32_z39(path)
            else:
                require(restart.digest(path/'ramses_final3d')==L_BINARY,'wrong LCDM writer')
                if jobs[m] != '1804895':
                    require(load(path/'policy.json')['hydro_transport'] == 'llf_sonic_minmod',
                            'replacement LCDM must use the verified LLF transport')
                data = path/'output_00005/data_00005.h5'
        else:
            data = restart.verify_output(path,m)
        output.append(str(data))
    require(output==(previous/'snapshots.txt').read_text().split(), 'unexpected data files')
    return paths


def review_stellar_resolution(revision, stage, source, rar, resolution, report):
    scheduler.verify(resolution, f'G451_RESOLUTION_VERIFIED {stage}', revision,
                     'parents.sha256', 'inputs.sha256')
    for name in ('snapshots.txt', 'report.json'):
        require((resolution/name).read_bytes() == (source/name).read_bytes(),
                'resolution used a different paired output')
    require((resolution/'stellar_rar.json').read_bytes() == (rar/'pair.json').read_bytes(),
            'resolution used a different stellar-frame measurement')
    return stellar_resolution(report, load(resolution/'resolution.json'))


def dependent_stellar_axes(report):
    """Use the association defining the measured rings, not all stars in the box."""
    affected = []
    for model in ('l', 'q'):
        row = report['models'][model]
        selected, group = row['selected'], row['group']
        require(all(group[key] == selected[key] for key in
                    ('first_star_id', 'stars', 'centre_box', 'stellar_mass_msun')),
                'spin measurement used a different stellar association')
        motion = group['kinematics']
        require(motion and motion['spin_axis'] is not None, 'streaming interval lacks a stellar axis')
        if axis_depends_on_one_star(group['stars'], motion['leave_one_out_spin']):
            affected.append(model)
    return affected


def review_rotation(revision, z, pair, analysis, res_id):
    source = ANALYSIS/f'g451_pair_update_{pair}'
    rar = ANALYSIS/f'g451_rar_epoch_{analysis}'
    resolution = ANALYSIS/f'g451_resolution_{res_id}'
    stage = f'z{z}'
    result = dict(stage=stage, paired_analysis=pair, rar_analysis=analysis, resolution_analysis=res_id,
                  common_radii_proper_kpc=[], candidate_intervals_proper_kpc=[],
                  lcdm_resolution=None, decision='continue_hydro')
    if not (rar/'COMPLETE').is_file():
        return result
    scheduler.verify(rar, f'G451_RAR_EPOCH_VERIFIED {stage}', revision, 'parents.sha256', 'inputs.sha256')
    for name in ('snapshots.txt', 'report.json'):
        require((rar/name).read_bytes() == (source/name).read_bytes(), 'RAR used a different paired output')
    report = load(rar/'pair.json')
    require(report['stage'] == stage and math.isclose(report['aexp'], 1/(1+z), rel_tol=1.e-11),
            'RAR measurement has a different epoch')
    result.update(rotation_candidates(report))
    if result['candidate_intervals_proper_kpc'] and (resolution/'COMPLETE').is_file():
        verdict = review_stellar_resolution(revision, stage, source, rar, resolution, report)
        result['lcdm_resolution'] = verdict
        dependent = dependent_stellar_axes(report)
        result['single_star_dependent_models'] = dependent
        if verdict['meets_target'] and not dependent:
            result['decision'] = 'compare_stellar_frame_curves'
    return result


def plan_first(paths, jobs, table, builds, evidence):
    """Use both native rates or the measured LCDM rank speedup."""
    if load(paths['l']/'policy.json').get('route') == 'llf32':
        return plan_next(paths, jobs, 39, table, builds)
    models = {}
    for m, other in (('l','q'),('q','l')):
        parent, peer = paths[m], paths[other]
        state = load(parent/'summary.json')
        peak = scheduler.memory(table,m,jobs[m],state,load(evidence/f'{m}_baseline.json'),ranked=m=='q')
        measured = series(parent,m,5,table[jobs[m]],fixed_parent=m=='q')
        factor = load(evidence/'old_resources.json')[m]['forecasts']['z39_to_z29']['previous_max_ratio']
        rate = project([measured],m,1/30,factor)
        if m=='l':
            trials = [load(evidence/f'history{n}.json') for n in (8,32)]
            bound = projected_cost(m,[rate],trials)
            expected, stress = bound['projected_hours'], bound['stress_hours']
            count = bound['maximum_steps']
        else:
            require(fits(rate,1/30),'QUMOND needs a shorter interval at the measured rate')
            expected, stress = rate['longest_hours'], rate['stress_hours']
            count = max(row['steps'] for row in rate['windows'].values())
        Path(m).mkdir()
        with chdir(m):
            shutil.copyfile(TOOLS/'zoom_hydro_runtime.sh','zoom_hydro_runtime.sh')
            deck = restart.prepare(m,parent,load(peer/'summary.json'),5,restart.LAYOUT[m][3],builds,'early64')
            sha = restart.digest(Path('effective.nml'))
        models[m] = dict(policy=deck, effective_sha256=sha, resources=dict(
            memory=peak, measured=measured[0], expected_hours=expected, stress_hours=stress,
            maximum_steps=count))
    return dict(target_z=29,mode='--recovered-z39',models=models,fit=True)


def plan_next(paths,jobs,z,table,builds):
    p = same.stage(paths,jobs,z,table,builds,TOOLS/'zoom_hydro_runtime.sh')
    require(p['fits'],'measured resources require a shorter G451 continuation')
    for row in p['models'].values():
        cost = row['resources']['full_window_estimate']
        row['resources'].update(expected_hours=cost['longest_hours'],stress_hours=cost['stress_hours'])
    return p


def reuse_qumond(job, parent, staged, bill):
    state = bill['State'].split()[0]
    if state in ('PENDING', 'CONFIGURING', 'RUNNING', 'COMPLETING', 'SUSPENDED'):
        line = subprocess.check_output(
            ['sacct', '-nPX', '-j', job, '-o', 'SubmitLine%2048'], text=True)
        argv = shlex.split(line)
        expected = ['g451', '--qumond-z39', parent.name.rsplit('_', 1)[1],
                    'q', staged['effective_sha256']]
        require(len(argv) >= 9 and Path(argv[0]).name == 'sbatch' and
                Path(argv[-8]).name == 'g451_resume.sbatch' and
                re.fullmatch('[a-f0-9]{40}', argv[-7]) and argv[-6:-1] == expected and
                re.fullmatch('[1-9][0-9]*', argv[-1]), 'different queued QUMOND input')
        return job
    if state in ('CANCELLED', 'NODE_FAIL', 'BOOT_FAIL', 'PREEMPTED', 'REVOKED'):
        return None
    require(state == 'COMPLETED' and bill['ExitCode'] == '0:0', 'QUMOND advance still needs a result')
    run = RUNS/f'g451_z29_q_{job}'
    pin = (run/'revision.txt').read_text().strip()
    require(re.fullmatch('[a-f0-9]{40}', pin), 'invalid QUMOND advance revision')
    scheduler.verify(run, 'G451_Z29_VERIFIED q', pin, 'inputs.sha256', 'logs.sha256', 'checkpoint.sha256')
    actual = load(run/'policy.json')
    require(actual['route'] == 'qfirst39' and
            actual['population'] == {'q': staged['policy']['population']['q']},
            'different QUMOND parent inventory')
    require(restart.digest(run/'effective.nml') == staged['effective_sha256'],
            'QUMOND advance used a different continuation input')
    checkpoint = run/'output_00005/data_00005.h5'
    require(checkpoint.resolve(strict=True) == parent/'output_00005/data_00005.h5',
            'different QUMOND parent snapshot')
    recorded = (run/'inputs.sha256').read_text().splitlines()
    for name in ('artifacts.sha256', 'checkpoint.sha256'):
        source = parent/name
        require(f'{restart.digest(source)}  {source}' in recorded, 'different QUMOND parent manifest')
    restart.verify_output(run, 'q')
    return job


def checked_advance(job, parent, staged, bill):
    state = bill['State'].split()[0]
    checkpoint = RUNS/f'g451_z29_q_{job}'/'checkpoint.sha256'
    receipt = restart.digest(checkpoint) if state == 'COMPLETED' and bill['ExitCode'] == '0:0' else None
    reused = reuse_qumond(job, parent, staged, bill)
    advance = dict(job=job, state=bill['State'], reused=reused is not None)
    if receipt is not None:
        # reuse_qumond checks the output, parent, executable and deck.
        require(reused == job and restart.digest(checkpoint) == receipt,
                'QUMOND manifest changed during verification')
        advance.update(state=state, checkpoint_manifest_sha256=receipt)
    return reused, advance


def hydro_args(revision, owner, z, jobs, model, plan):
    other = 'q' if model=='l' else 'l'
    data = plan['models'][model]
    n = restart.LAYOUT[model][3]
    mem = data['resources'].get('requested_per_rank_gib', scheduler.GIB[model])
    hours = min(46, math.ceil(max(1.5*data['resources']['expected_hours'],
                                   data['resources']['stress_hours'])))
    require(0<hours and data['policy']['reader_ranks']==n,'invalid hydro allocation')
    return ['--job-name=rar-g451-z'+str(TARGETS[z])+'-'+model,
            '--dependency=afterok:'+owner, '--ntasks='+str(n), '--mem-per-cpu='+str(mem)+'G',
            f'--time={hours:02d}:00:00', str(TOOLS/'g451_resume.sbatch'),revision,
            'g451',plan['mode'],jobs[model],model,jobs[other],data['effective_sha256']]


def pair_args(revision,owner,z,jobs,children,pair,pair_revision,number,*,verified_q=False,chain=False):
    # Slurm can discard finished job IDs after MinJobAge. A reused, fully
    # verified QUMOND checkpoint is still an input to the paired measurement.
    waiting = [owner, children['l']]
    if not verified_q:
        waiting.append(children['q'])
    end = 'z'+str(TARGETS[z])
    args = ['--job-name=rar-g451-'+end+'-kin']
    if not chain:
        args.extend(['--time=00:30:00','--mem=8G'])
    script = 'g451_epoch_chain.sbatch' if chain else 'g451_pair_update.sbatch'
    args.extend(['--dependency=afterok:'+':'.join(waiting), str(TOOLS/script),
                 revision,end,pair,pair_revision,children['l'],children['q']])
    if z!=39:
        args.extend([jobs['l'],jobs['q'],f'{number:05d}'])
    return args


def dispatch(revision,owner,z,jobs,pair,pair_revision,plan,claim,submit,*,reused_q=None,chain=False):
    # Children require the successful end of this controller. An incomplete
    # graph cannot start either integration or reserve a later restart.
    advance = plan.get('qumond_advance', {})
    receipt = advance.get('checkpoint_manifest_sha256')
    verified_q = receipt is not None
    if verified_q:
        require(reused_q is not None and re.fullmatch('[1-9][0-9]*', reused_q)
                and advance.get('job') == reused_q and advance.get('state') == 'COMPLETED'
                and advance.get('reused') is True and
                re.fullmatch('[a-f0-9]{64}', receipt) and
                restart.digest(RUNS/f'g451_z29_q_{reused_q}'/'checkpoint.sha256') == receipt,
                'invalid completed QUMOND checkpoint receipt')
    claim.mkdir()
    children = {}
    if reused_q is not None:
        require(z == 39 and plan['mode'] == '--same-z39' and
                re.fullmatch('[1-9][0-9]*', reused_q) and
                reused_q not in (*jobs.values(), pair, owner), 'invalid reused QUMOND job')
        children['q'] = reused_q
        row = dict(role='q', id=reused_q, status='reused')
        if verified_q:
            row['checkpoint_manifest_sha256'] = receipt
        (claim/'children.jsonl').write_text(json.dumps(row)+'\n')
        print(json.dumps(row), flush=True)
    opts = [('--partition=normal,normal1,normal2' if chain and x == '--partition=normal' else x)
            for x in scheduler.OPTS]
    def add(role, args):
        job = submit(opts+args)
        require(re.fullmatch('[1-9][0-9]*',job) and
                job not in (*children.values(),*jobs.values(),pair,owner),'invalid new Slurm job')
        children[role] = job
        row = dict(role=role,id=job,argv=opts+args)
        if role in jobs:
            row['namelist'] = str(RUNS/f'g451_z{TARGETS[z]}_{role}_{job}'/'effective.nml')
        with (claim/'children.jsonl').open('a') as stream:
            stream.write(json.dumps(row)+'\n')
        print(json.dumps(row),flush=True)
    for model in ('l','q'):
        if model not in children:
            add(model,hydro_args(revision,owner,z,jobs,model,plan))
    number = plan['models']['q']['policy']['input_number']
    add('pair',pair_args(revision,owner,z,jobs,children,pair,pair_revision,number,
                         verified_q=verified_q,chain=chain))
    if chain:
        return children
    end = TARGETS[z]
    dependency = '--dependency=afterok:'+owner+':'+children['pair']
    followup = ['--job-name=rar-g451-forward-z'+str(end), dependency,
                str(TOOLS/'g451_forward.sbatch'), revision, str(end),
                children['l'], children['q'], children['pair'], revision]
    if end in (29, 24):
        add('forward',followup)
    diagnostics = {
        'rar': ['--job-name=rar-g451-rar-z'+str(end), dependency,
                str(TOOLS/'g451_rar_epoch.sbatch'), revision, children['pair'], revision],
        'resolution': ['--job-name=rar-g451-res-z'+str(end), dependency,
                       str(TOOLS/'g451_resolution.sbatch'), revision, 'z'+str(end),
                       children['pair'], children['q'], revision],
    }
    if end in ROTATION_REVIEW_EPOCHS:
        diagnostics['forward'] = followup
    for role, args in diagnostics.items():
        if role == 'resolution' and 'rar' in children:
            # Reuse the selected stellar centre if the RAR job succeeded.
            args[1] += ',afterany:'+children['rar']
            args.append(children['rar'])
        if role == 'forward':
            # A diagnostic failure leaves the paired evolution eligible.
            review_jobs = [children.get(name, '0') for name in ('rar', 'resolution')]
            submitted = [job for job in review_jobs if job != '0']
            if submitted:
                args[1] += ',afterany:'+':'.join(submitted)
            args.extend(review_jobs)
        try:
            add(role,args)
        except (OSError, subprocess.CalledProcessError, ValueError) as error:
            # Diagnostics must not prevent already-queued hydro from starting.
            row = dict(role=role,status='submission_failed',argv=scheduler.OPTS+args,error=str(error))
            with (claim/'children.jsonl').open('a') as stream:
                stream.write(json.dumps(row)+'\n')
            print(json.dumps(row),flush=True)
    return children


def local_epoch(owner, revision, z, left, right, pair, pair_revision, evidence):
    """Allow the same allocation ID only for the staged, verified epoch chain."""
    if z == 39 or pair != owner:
        return False
    require(re.fullmatch('[1-9][0-9]*', owner), 'invalid allocation')
    root = ANALYSIS/f'g451_epoch_chain_{owner}'
    expected = (owner, owner) if z in ROTATION_REVIEW_EPOCHS else ()
    require((z in TARGETS or z == 0) and pair_revision == revision and evidence == expected
            and (root/'job.sbatch').read_bytes() == (TOOLS/'g451_epoch_chain.sbatch').read_bytes()
            and (root/'binding.txt').read_text().split() ==
                [revision, f'z{z}', owner, left, right]
            and not (root/'FAILED').exists(), 'unverified paired epoch ownership')
    return True


def main(revision,z,left,right,pair,pair_revision,*evidence):
    owner = os.environ['SLURM_JOB_ID']
    z = int(z)
    reviewing = z in ROTATION_REVIEW_EPOCHS
    advanced_q = None
    if z == 39 and len(evidence) == 2:
        mass, advanced_q = evidence
        evidence = (mass,)
    joint_analysis = z == 39 and evidence == (pair,)
    job_ids = (owner, left, right)
    shared = local_epoch(owner,revision,z,left,right,pair,pair_revision,evidence)
    if not (shared or (joint_analysis and pair == owner and revision == pair_revision)):
        job_ids += (pair,)
    if not (shared or joint_analysis):
        job_ids += tuple(i for i in evidence if not reviewing or i != '0')
    if advanced_q is not None:
        job_ids += (advanced_q,)
    expected_evidence = 2 if reviewing else int(z == 39)
    require((z in TARGETS or z == 0) and all(re.fullmatch('[1-9][0-9]*',i) for i in job_ids)
            and len(set(job_ids)) == len(job_ids) and len(evidence) == expected_evidence
            and all(re.fullmatch('[a-f0-9]{40}',v) for v in (revision,pair_revision)),'invalid job binding')
    jobs = dict(l=left,q=right)
    paths = pair_paths(z,jobs,pair,pair_revision,evidence[0] if z==39 else None)
    if reviewing:
        review = review_rotation(revision,z,pair,*evidence)
        if z == 0 and review['decision'] == 'continue_hydro':
            if 'candidate_intervals_by_model_proper_kpc' not in review:
                reason = 'missing_rar_measurement'
            elif not review['candidate_intervals_proper_kpc']:
                reason = 'no_shared_rotation_interval'
            elif review['lcdm_resolution'] is None:
                reason = 'missing_resolution_measurement'
            elif not review['lcdm_resolution']['meets_target']:
                reason = 'insufficient_cdm_resolution'
            else:
                require(review['single_star_dependent_models'], 'unexpected terminal review')
                reason = 'stellar_axis_depends_on_one_star'
            review.update(decision='stop_at_present', reason=reason)
        save('rotation_review.json',review)
        print(json.dumps(review),flush=True)
        if z == 0 or review['decision']=='compare_stellar_frame_curves':
            return
    accounting_jobs = [left, right]
    if advanced_q is not None:
        accounting_jobs.append(advanced_q)
    table = scheduler.accounting(accounting_jobs)
    builds = BASE/'builds'
    plan = plan_first(paths,jobs,table,builds,Path.cwd()) if z==39 else plan_next(paths,jobs,z,table,builds)
    estimated = sum(row['policy']['estimated_dump_bytes'] for row in plan['models'].values())
    free = shutil.disk_usage(RUNS).free
    require(free > 2*estimated+8*1024**3,'insufficient parameter and checkpoint space')
    for row in plan['models'].values():
        d = row['policy']
        require(d['expected_new_dumps']==d['noutput']==1 and d['expected_backups']==0 and
                d['periodic_steps']==d['fbackup']==10**9 and
                math.isclose(d['scheduled_aout'],1/(1+TARGETS[z]),rel_tol=1.e-12), 'output schedule')
    plan.update(source_z=z,expected_pair_bytes=estimated,free_bytes=free,parents=jobs,paired_analysis=pair)
    reused_q = None
    if advanced_q is not None:
        require(plan['mode'] == '--same-z39', 'QUMOND advance requires the 32-rank LCDM route')
        bill = table[advanced_q]
        reused_q, plan['qumond_advance'] = checked_advance(advanced_q, paths['q'], plan['models']['q'], bill)
    plan['analysis_execution'] = 'paired_epoch_chain'
    save('plan.json',plan)
    print(json.dumps(plan),flush=True)
    queue = subprocess.check_output(['squeue','-u',os.environ['USER'],'-h','-o','%i|%j|%o'],text=True)
    for row in queue.splitlines():
        jid,name,cmd = row.split('|',2)
        if jid not in (owner, reused_q):
            require(not name.startswith(f'rar-g451-z{TARGETS[z]}-') and
                    not re.search(r'g451_resume[.]sbatch .*\b(?:'+left+'|'+right+r')\b',cmd),
                    'another G451 continuation is scheduled')
    claim = ANALYSIS/f'g451_forward_z{z}_{left}_{right}'
    env = {key:value for key,value in os.environ.items()
           if not key.startswith(('SLURM_','SLURMD_','SBATCH_'))}
    scripts = {name:TOOLS/(f'g451_{name}.sbatch')
               for name in ('resume','pair_update','forward','rar_epoch','resolution','epoch_chain')}
    def submit(argv):
        script, = [p for p in scripts.values() if str(p) in argv]
        # The next controller stages new copies in its own directory.
        if script.name=='g451_forward.sbatch':
            assert script.read_bytes()==Path('job.sbatch').read_bytes()
        job = subprocess.check_output(argv,text=True,env=env).strip()
        require(re.fullmatch('[1-9][0-9]*',job),'unrecognized submitted job')
        stored = subprocess.check_output(['scontrol','write','batch_script',job,'-'])
        require(stored==script.read_bytes(),'Slurm stored different job content')
        return job
    ids = dispatch(revision,owner,z,jobs,pair,pair_revision,plan,claim,submit,reused_q=reused_q,chain=True)
    shutil.copyfile(claim/'children.jsonl','children.jsonl')
    save('jobs.json',ids)


if __name__=='__main__':
    assert __debug__
    main(*sys.argv[1:])
