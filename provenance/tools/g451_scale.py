"""Compare the first four G451 updates with the historical run at the original rank count."""
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np

from check_qumond_cosmo_step import records


def read(name):
    return json.loads(Path(name).read_text())


def write(name, data):
    Path(name).write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


def cost(gas, times, total, ranks):
    """Use the same three post-startup intervals in the inventory and wall clock."""
    first, last = map(float, gas[[0, -1], 1])
    assert 0 < first < last < 1 and len(gas) == len(times) == 4
    seconds = sum(times[1:])
    advance = float(np.log(last/first))
    return dict(a_begin=first, a_end=last, delta_ln_a=advance,
                wall_s=seconds, ln_a_per_hour=3600*advance/seconds,
                core_hours=ranks*seconds/3600, four_step_core_hours=ranks*total/3600,
                slowest_s=max(times[1:]), fastest_s=min(times[1:]))


def unpack(log, meta, old):
    model, start = meta['model'], meta['step']
    q = model=='q'
    rank = meta['original'] if old else meta['ranks']
    counts = meta['old_octs'] if old else meta['new_octs']
    markers = ['FFTW3 CPU direct Poisson solver enabled', 'STELLAR_SOURCE_RESTART_IDENTITY_PASS',
               'HDF5: streaming restore with saved Hilbert ownership']
    markers += [f'HDF5 {name} restore done.' for name in ('AMR','hydro','poisson','particle')]
    markers += ['RAR_QUMOND_FFT_PRECOND_V1'] if q else ['FFT direct solve DONE']
    for marker in markers:
        assert marker in log, marker
    match, = re.findall(r'VARCPU balance: ndomain=(\d+) total_grids=(\d+) per-domain min/max/mean=(\d+)/(\d+)/',log)
    assert list(map(int,match))==[rank,sum(counts),min(counts),max(counts)]
    blocks = log.split('Time elapsed since last coarse step:')
    assert len(blocks)==5
    times = [float(x.split()[0]) for x in blocks[1:]]
    assert np.all(np.isfinite(times)) and min(times)>0.
    total = [float(x) for x in re.findall(r'Total running time:\s+(\S+)\s+s',log)]
    assert len(total)==4 and np.all(np.diff(total)>0)
    # RAMSES prints per-step timings to 0.01 seconds. Exclude the first step
    # from the rate and check the other three against the cumulative clock.
    np.testing.assert_allclose(np.diff(total),times[1:],rtol=0,atol=0.03)
    keys = np.arange(start,start+4)
    lines = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1', log)
    tag = 'after_native_birth' if q else 'after_cooling'
    gas = records(lines,'RAR_GLOBAL_INVENTORY_V1'+tag,34 if q else 33)
    np.testing.assert_array_equal(gas[:,0],keys)
    assert np.isfinite(gas).all() and (gas[:,3]>0).all() and (gas[:,7]>0).all()
    nvar=19 if q else 18
    assert (gas[:,2]==nvar).all() and (np.diff(gas[:,1])>0).all()
    assert (gas[:,nvar+2]>0).all() and (gas[:,nvar+3]>0).all()
    assert (gas[:,nvar+4]==(0 if q else 51043042)).all()
    stats=dict(ranks=rank,peak_over_mean=max(counts)/np.mean(counts),seconds=times,
               elapsed_through_fourth=total[-1],mean_excluding_first=np.mean(times[1:]),
               gas=gas.tolist(),cost=cost(gas,times,total[-1],rank))
    if q:
        fields=records(log,'RAR_QUMOND_PUBLICATION_V1',10)
        mesh=records(log,'RAR_QUMOND_MPI_REGRID_V1',4)
        clocks=records(log,'RAR_QUMOND_EVOLVE_END_V1',5)
        np.testing.assert_array_equal(clocks[:,0], keys)
        np.testing.assert_allclose(clocks[:,3], .0425, rtol=0, atol=1.e-12)
        assert fields.shape==(1+2*len(keys)+len(mesh),10) and len(mesh)>0
        assert np.isfinite(fields).all() and fields[0,2]==48499508 and fields[-1,0]==keys[-1]
        assert np.max(abs(fields[:,5:7]))<=1.e-9 and np.max(abs(fields[:,7]))<=1.e-12
        assert np.all(fields[:,9]>0) and not gas[:,23:].any()
        stats.update(fields=fields.tolist(),regrids=mesh.tolist(),clocks=clocks.tolist(),
                     iterations=int(fields[:,3:5].sum()),peak_residual=np.max(abs(fields[:,5:7])))
    else:
        np.testing.assert_array_equal(records(log,'RAR_LCDM_PRIMORDIAL_RESTART_TEST_V1',2),[[rank,start]])
        stats['sink_seconds']=[float(x) for x in re.findall(r'create_sink\s*:\s+(\S+)\s+s',log)]
        # The double-precision scale factor is compared above via the inventory.
        assert len(stats['sink_seconds'])==4
    return stats


def check():
    meta = read('layout.json')
    h5 = Path('output_00003/data_00003.h5')
    assert h5.stat().st_size==meta['bytes']
    with h5py.File(h5,'r') as f:
        h = f['header'].attrs
        assert h['ncpu'].item()==meta['ranks'] and h['nstep_coarse'].item()==meta['step']
        assert len(meta['new_octs'])==meta['ranks']
        assert max(meta['new_octs'])*2 < meta['gridmax']==h['ngridmax'].item()
        assert max(meta['new_particles'])*2 < meta['partmax']
        # Match the exact epoch before comparing the two four-step intervals.
        np.testing.assert_allclose(h['aexp'].item(),0.016713407728917315,rtol=1.e-11,atol=0)
        if meta['model']=='l':
            src = meta['source']
            assert src['old_mpi']==meta['original'] and src['new_mpi']==meta['ranks']
            record = f['particles/stellar_source_model_values']
            assert src['index']==len(record)-18
            np.testing.assert_array_equal(record[-20:-15], [16., 1., meta['ranks'], 8., 20.])
        assert f['particles'].attrs['nstar_tot'].item()==f['sinks'].attrs['nsink'].item()==0
        np.testing.assert_array_equal(f['particles/npart_per_cpu'][:],meta['new_particles'])
        for k,v in meta['by_level'].items():
            np.testing.assert_array_equal(f['amr/level_'+k+'/ngrid_per_cpu'][:],v)
    old = unpack(Path('reference.txt').read_text(),meta,True)
    write('baseline.json',old)
    print('Verified reference',meta['model'],old['ranks'],old['seconds'],flush=True)


def compare():
    meta = read('layout.json')
    old = read('baseline.json')
    log = Path('rank_0.log').read_text()
    assert 'Run completed' in log
    new = unpack(log,meta,False)
    write('trial.json',new)
    ref,test = (np.array(s['gas']) for s in (old,new))
    n = int(ref[0,2])
    np.testing.assert_array_equal(test[:,[0,2,n+3,n+4]],ref[:,[0,2,n+3,n+4]])
    np.testing.assert_allclose(test[:,1],ref[:,1],rtol=1.e-11,atol=0)
    # Keep the production criterion. Report a measurement even when it rejects the run.
    violations = ~np.isclose(test, ref, rtol=1.e-7, atol=1.e-25)
    delta = test[:,4:7]-ref[:,4:7]
    scale = np.sqrt(2*ref[:,3]*ref[:,7])
    mismatches = [dict(step=int(ref[i,0]),column=int(k),original=ref[i,k],value=test[i,k])
                  for i,k in np.argwhere(violations)]
    ratio = old['mean_excluding_first']/new['mean_excluding_first']
    rate_ratio = new['cost']['ln_a_per_hour']/old['cost']['ln_a_per_hour']
    np.testing.assert_allclose(rate_ratio,ratio,rtol=1.e-7,atol=0)
    result = dict(model=meta['model'],start=meta['step'],ranks=[old['ranks'],new['ranks']],
                  throughput_ratio=rate_ratio,
                  core_hour_ratio=new['cost']['core_hours']/old['cost']['core_hours'],
                  cost=[old['cost'],new['cost']],
                  baseline=old['seconds'],trial=new['seconds'],speedup_excluding_first=ratio,
                  inventory_violations=mismatches,peak_momentum_error_over_energy_scale=max(np.linalg.norm(delta,axis=1)/scale),
                  speedup_with_startup=old['elapsed_through_fourth']/new['elapsed_through_fourth'],
                  relative_efficiency=ratio*old['ranks']/new['ranks'],
                  max_relative_gas_error=max(abs(test[:,3]/ref[:,3]-1)),
                  max_relative_energy_error=max(abs(test[:,7]/ref[:,7]-1)),
                  max_relative_tagged_error=max(abs(test[:,n+2]/ref[:,n+2]-1)))
    if meta['model']=='q':
        a,b=(np.array(s['fields']) for s in (old,new))
        np.testing.assert_array_equal(a[:,[0,2]],b[:,[0,2]])
        np.testing.assert_allclose(a[:,1],b[:,1],rtol=0,atol=1.e-11)
        np.testing.assert_allclose(a[:,9],b[:,9],rtol=1.e-7,atol=0)
        np.testing.assert_allclose(old['clocks'],new['clocks'],rtol=1.e-10,atol=1.e-14)
        result.update(max_relative_force_amplitude_change=max(abs(b[:,9]/a[:,9]-1)),
                      peak_residual=new['peak_residual'],iterations=[old['iterations'],new['iterations']])
    write('comparison.json',result)
    print(json.dumps(result,indent=2),flush=True)
    np.testing.assert_allclose(test[:,3:],ref[:,3:],rtol=1.e-7,atol=1.e-25)


if __name__=='__main__':
    {'check':check,'compare':compare}[sys.argv[1]]()
