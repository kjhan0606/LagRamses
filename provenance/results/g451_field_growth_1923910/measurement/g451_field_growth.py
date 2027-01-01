"""Separate physical-time increments of a box norm from same-time mesh changes in G451."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import multiprocessing
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from check_qumond_cosmo_step import records

EPOCHS = [
    ('step621', 4, '1804836', '1804835', .020007157295233967),
    ('z39', 5, '1913267', '1910324', .025),
]
# Read only the immutable prefix ending with the last selected Main step.
LOGS = [('g451_z39_q_1910324', 621, 779, 7397120,
         '695d09f2d287d5a2e1167a43efcd50bd3d4a43269c37d953a4bdfe1a38d5cd93'),
        ('g451_z29_q_1913546', 779, 892, 5089398,
         '95dde496c7ea81340e59d50193234db5b5b85dd8909fa6defe2d9d70bcead778')]


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def meta(info):
    result = {}
    for line in info.read_text().splitlines():
        key, sep, val = line.partition('=')
        if sep and key.strip() in ('aexp', 'time', 'boxlen', 'unit_l', 'unit_t', 'nstep_coarse'):
            check(key.strip() not in result, 'duplicate header key')
            result[key.strip()] = float(val.replace('D','E'))
    check(result['unit_l'] > 0 and result['unit_t'] > 0 and result['boxlen'] == 1, 'box units')
    return result


def factor(header):
    # RAMSES length and time units scale as a and a^2 respectively.
    return .01 * header['unit_l'] / header['unit_t']**2 * header['aexp']**3


def history(text, start, stop, header):
    n = stop-start
    indices = np.arange(start, stop)
    pub, steps, mesh, gas = [records(text, tag, width) for tag, width in [
        ('RAR_QUMOND_PUBLICATION_V1',10), ('RAR_QUMOND_EVOLVE_END_V1',5),
        ('RAR_QUMOND_MPI_REGRID_V1',4), ('RAR_GLOBAL_INVENTORY_V1after_native_birth',34)]]
    check(n > 0 and header['nstep_coarse'] == start, 'invalid starting step')
    check(len(pub) == 1+3*n and all(np.isfinite(x).all() for x in (pub,steps,mesh,gas)), 'missing or invalid fields')
    check((pub[:,9] > 0).all() and (pub[:,2] > 0).all() and np.max(abs(pub[:,5:7])) <= 1e-9
          and np.max(abs(pub[:,7])) <= 1e-12, 'invalid force or solver convergence')
    for a in (steps, mesh, gas):
        np.testing.assert_array_equal(a[:,0], indices)
    check((gas[:,2] == 19).all() and not gas[:,23:].any(), 'expected gas alone')
    check((steps[:,3] > 0).all() and (gas[:,3] > 0).all(), 'nonpositive clock or mass')
    np.testing.assert_allclose(steps[:,4], gas[:,3], rtol=1e-10, atol=0)
    np.testing.assert_allclose(gas[:,3], gas[0,3], rtol=1e-10, atol=0)
    np.testing.assert_array_equal(pub[:,0], np.r_[start, np.repeat(indices,3)])
    # The first field is the loaded state. Each subsequent group of three
    # follows the hydro step, mesh replacement and stellar source update.
    before, after, end = pub[1::3], pub[2::3], pub[3::3]
    times = np.r_[header['time'], steps[:,2]]
    np.testing.assert_allclose(pub[0,1],times[0],rtol=0,atol=2e-11)
    np.testing.assert_allclose(steps[:,1],times[:-1],rtol=0,atol=2e-11)
    np.testing.assert_allclose(np.diff(times),steps[:,3],rtol=0,atol=2e-11)
    for a in (before, after, end, mesh):
        np.testing.assert_allclose(a[:,1],times[1:],rtol=0,atol=2e-11)
    np.testing.assert_array_equal(before[:,2], pub[:-1:3,2])
    np.testing.assert_array_equal(before[:,2], mesh[:,2])
    np.testing.assert_array_equal(after[:,2], mesh[:,3])
    np.testing.assert_array_equal(end[:,2], mesh[:,3])
    np.testing.assert_array_equal(end[:,2], gas[:,22])
    expansion = np.r_[header['aexp'],gas[:,1]]
    check((np.diff(expansion)>0).all(), 'expansion must advance')
    code = np.column_stack((pub[:-1:3,9],before[:,9],after[:,9],end[:,9]))
    a = np.column_stack((expansion[:-1], np.repeat(expansion[1:,None],3,axis=1)))
    # Log ratios add exactly along a trajectory of positive scalar norms.
    delta = np.diff(np.log(code) - 3*np.log(a), axis=1)
    initial = float(code[0,0]*factor(header)/a[0,0]**3)
    final = float(code[-1,-1]*factor(header)/a[-1,-1]**3)
    np.testing.assert_allclose(delta.sum(),np.log(final/initial),rtol=0,atol=1e-12)
    report = dict(first_step=start, end_step=stop, updates=n, start_z=1/expansion[0]-1,
                  end_z=1/expansion[-1]-1, initial_rms_m_s2=initial, final_rms_m_s2=final,
                  final_leaves=int(end[-1,2]), peak_solver_residual=float(np.max(abs(pub[:,5:7]))),
                  peak_relative_phantom_imbalance=float(np.max(abs(pub[:,7]))))
    for i,key in enumerate(('evolution','regrid','refresh')):
        report[key] = dict(log_ratio=float(delta[:,i].sum()),
                           sum_absolute_log_changes=float(np.abs(delta[:,i]).sum()),
                           peak_absolute_log_change=float(np.abs(delta[:,i]).max()),
                           peak_end_step=int(start+1+np.argmax(np.abs(delta[:,i]))))
    report['proper_acceleration_ratio'] = final/initial
    report['code_norm_ratio'] = float(code[-1,-1]/code[0,0])
    return report, np.column_stack((indices+1, expansion[1:], mesh[:,2:4], code, delta))


def epochs(runs):
    results = []
    for (folder, start, stop, size, digest), (_, number, *_) in zip(LOGS, EPOCHS, strict=True):
        run = runs/folder
        with (run/'rank_0.log').open('rb') as f:
            data = f.read(size)
        check(hashlib.sha256(data).hexdigest() == digest, 'rank log prefix changed')
        header = meta(run/f'output_{number:05d}/info_{number:05d}.txt')
        report, rows = history(data.decode(),start,stop,header)
        report.update(path=str(run/'rank_0.log'), prefix_bytes=size, prefix_sha256=digest)
        results.append(report)
        np.savetxt(f'steps_{start}_{stop}.csv', rows, delimiter=',',comments='',fmt='%.17g',
                   header='end_step,a,leaves_in,leaves_out,start_code,evolved_code,regridded_code,final_code,'
                          'dln_proper_evolution,dln_regrid,dln_refresh')
    return results


class Moments:
    """Accumulate a volume average and a tracer mass average with a stable running mean."""
    def __init__(self):
        self.weight = self.variance = 0.
        self.mean = np.zeros(3)

    def add(self, force, weights):
        check(np.isfinite(weights).all() and (weights >= 0).all() and np.isfinite(force).all(),
              'invalid acceleration or weights')
        w = float(weights.sum())
        if w == 0:
            return
        mean = np.einsum('i,ij->j',weights,force)/w
        shifted = force-mean
        difference = mean-self.mean
        total = self.weight + w
        self.variance += (float(np.einsum('i,ij,ij->', weights,shifted,shifted))
                          + (w*self.weight/total)*float(difference@difference))
        self.mean += difference*(w/total)
        self.weight = total

    def stats(self, unit):
        check(self.weight > 0, 'empty selection')
        bulk2 = float(self.mean@self.mean)
        scatter2 = self.variance/self.weight
        return dict(weight=self.weight, mean_vector_m_s2=(unit*self.mean).tolist(),
                    rms_m_s2=float(unit*np.sqrt(scatter2+bulk2)),
                    rms_about_mean_m_s2=float(unit*np.sqrt(scatter2)))


def checkpoint(path, model, a, *, first_level=8):
    header = meta(path.with_name(path.name.replace('data_', 'info_').replace('.h5','.txt')))
    s = json.loads((path.parents[1]/'summary.json').read_text())
    volume, tagged = Moments(), Moments()
    leaves = selected = 0
    tracer_sum = clipped = 0.
    with h5py.File(path,'r') as f:
        h = f['header'].attrs
        check(s['model']==model and h['nstep_coarse'].item()==header['nstep_coarse']==s['step']
              and s['active_stars']==s['sinks']==s['cumulative_births']==0, 'wrong model or step')
        np.testing.assert_allclose([h['aexp'].item(),header['aexp'],s['aexp']],a,rtol=1e-11,atol=0)
        if model == 'q':
            check(h['qumond_force_enabled'].item()==1 and h['qumond_source_generation'].item()==s['step'],
                  'missing QUMOND field')
        for lev in range(first_level,21):
            name=f'level_{lev}'
            if name not in f['hydro']:
                continue
            gas = f['hydro'][name]
            flags = f['amr'][name]['son_flag']
            axes = [f['gravity'][name][f'f_{k}'] for k in (1,2,3)]
            slot = 18 if model=='l' else 19
            check(all(d.shape == flags.shape for d in [*axes,gas['uold_1'],gas[f'uold_{slot}']]),
                  'inconsistent mesh lengths')
            dv = 8.**(-lev)
            for pos in range(0,len(flags),262144):
                part = slice(pos,pos+262144)
                leaf = flags[part]==0
                if not leaf.any():
                    continue
                rho, tracer = [gas[f'uold_{k}'][part][leaf] for k in (1,slot)]
                check(np.isfinite(rho).all() and (rho>0).all(), 'bad gas density')
                frac = tracer/rho
                check(((frac>=-1e-7)&(frac<=1+1e-7)).all(), 'invalid tracer')
                force = np.column_stack([axis[part][leaf] for axis in axes]).astype(float)
                leaves += len(rho)
                selected += int(np.count_nonzero(frac>.5))
                tracer_sum += float(tracer.sum(dtype=float)*dv)
                clipped += float(np.maximum(-tracer,0.).sum(dtype=float)*dv)
                volume.add(force, np.full(len(rho),dv))
                tagged.add(force, np.maximum(tracer,0.)*dv)
    check(leaves==s['leaves'] and selected==s['tagged_leaves'] and volume.weight==1., 'incomplete mesh')
    np.testing.assert_allclose(tracer_sum,s['tagged_mass_box'],atol=0,rtol=1e-10)
    check(clipped<=1e-10*tracer_sum,'negative tracer contribution')
    unit = .01*header['unit_l']/header['unit_t']**2
    return dict(model=model,step=s['step'],aexp=s['aexp'],leaves=leaves, unit_m_s2=unit,
                negative_mass_fraction=clipped/tracer_sum, volume=volume.stats(unit), tracer=tagged.stats(unit))


def field_pair(paths, a, *, first_level=8):
    # A separate process per input prevents the global h5py lock from
    # serializing two otherwise independent AMR streams.
    with ProcessPoolExecutor(max_workers=2, mp_context=multiprocessing.get_context("spawn")) as pool:
        jobs = {m: pool.submit(checkpoint,paths[m],m,a,first_level=first_level) for m in "lq"}
        rows = {m: job.result() for m,job in jobs.items()}
    np.testing.assert_allclose(rows['l']['unit_m_s2'],rows['q']['unit_m_s2'],rtol=1e-6,atol=0)
    return rows


def study(runs):
    history_rows = epochs(runs)
    matched = {}
    for stage,number,l,q,a in EPOCHS:
        paths = {}
        for model, job in zip('lq',(l,q),strict=True):
            name = f'g451_{stage}_{model}_{job}'
            paths[model] = runs/name/f'output_{number:05d}/data_{number:05d}.h5'
        matched[stage] = field_pair(paths, a)
    stored = matched['z39']['q']['volume']['rms_m_s2']
    before, after = history_rows
    check(matched['z39']['q']['leaves']==before['final_leaves'], 'log and saved mesh disagree')
    results = dict(history=history_rows, matched=matched, z39={
        'writer_norm_over_saved':before['final_rms_m_s2']/stored,
        'restart_norm_over_saved':after['initial_rms_m_s2']/stored},
        z48_restart_norm_over_saved=before['initial_rms_m_s2']/matched['step621']['q']['volume']['rms_m_s2'])
    for model in 'lq':
        results[model+'_z39_over_z48'] = {
            area: {key:matched['z39'][model][area][key]/matched['step621'][model][area][key]
                   for key in ('rms_m_s2','rms_about_mean_m_s2')} for area in ('tracer','volume')}
    return results


if __name__ == '__main__':
    print(json.dumps(study(Path(sys.argv[1])),indent=2,allow_nan=False))
