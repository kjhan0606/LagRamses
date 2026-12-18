"""Guard and audit the conditional Group 434 pilot continuation."""
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import h5py
import numpy as np

BASE = Path('/gpfs/kjhan/RAR_QUMOND')
PARENT = BASE/'runs/qumond_g434_sources_1765640'
TARGET = .020
LIMIT = 160
BUDGET = 24*1024**3


def load(path):
    return json.loads(Path(path).read_text())


def save(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


def place(text):
    rows = [line.split() for line in text.splitlines()]
    assert len(rows)==16 and [int(r[0]) for r in rows]==list(range(16))
    assert all(len(r)==2 and re.fullmatch(r'[\w.-]+',r[1]) for r in rows)
    return [r[1] for r in rows]


def forecast(initial, advanced, recent, elapsed, remaining):
    # Conservative extrapolation, not a lower bound on future timesteps.
    assert 0 < initial < advanced and initial < TARGET
    assert len(recent)==8 and all(math.isfinite(x) and x>0 for x in [*recent,elapsed,remaining])
    steps = math.ceil((TARGET-initial)/(advanced-initial))
    estimate = math.ceil(1.5*steps*max(elapsed,*recent)) + 7200
    return dict(estimated_steps=steps, estimated_seconds=estimate,
                available_seconds=remaining, allowed=estimate<remaining and steps<LIMIT)


def bounded_steps(recent, elapsed, remaining):
    # Reserve three hours for startup, final output and validation. Never
    # lengthen the integrator timestep to meet an allocation deadline.
    assert len(recent)==8 and all(math.isfinite(x) and x>0 for x in [*recent,elapsed,remaining])
    return max(0,min(48,math.floor((remaining-10800)/(2*max(elapsed,*recent)))))


def make_deck(template, idx, first, steps=LIMIT):
    assert idx in (6,7) and 195<first<=355
    assert 1<=steps<=LIMIT
    for old,new in (('nrestart=5',f'nrestart={idx}'), ('nstepmax=355',f'nstepmax={first+steps}'),
                    ('foutput=1000000000',f'foutput={first+steps}')):
        assert template.count(' '+old+'\n')==1
        template=template.replace(' '+old+'\n',' '+new+'\n')
    return template


def prepare(preflight, repeat, elapsed, remaining):
    first = load(preflight/'reference.json')
    again = load(repeat/'reference.json')
    assert first==again and 0<first['final_scale_factor']<TARGET
    idx = first['index']
    for d in (preflight,repeat):
        result=load(d/'recovery.json')
        assert result['status']=='one_synchronous_step_only' and result['reference']==first
        assert result['step']==load(d/'summary.json')
        assert result['step']['completed_steps']==1 and result['step']['final_coarse_step']==first['final_coarse_step']+1
        assert result['placement']==(d/'placement.txt').read_text().splitlines()
        place((d/'placement.txt').read_text())
        assert (d/'restart_id').read_text().strip()==f'{idx:05d}'
    a=load(preflight/'summary.json')
    b=load(repeat/'summary.json')
    for k in ('stars','sinks','final_leaves','final_coarse_step'):
        assert a[k]==b[k]
    for k in ('final_scale_factor','timesteps','gas_mass','final_gas_energy','rms_force'):
        np.testing.assert_allclose(a[k],b[k],rtol=5e-8,atol=0,equal_nan=False)
    recent = [float(v) for v in re.findall(r'Time elapsed since last coarse step:\s*([0-9.Ee+-]+)',
                                         (PARENT/'rank_0.log').read_text())][-8:]
    plan=forecast(first['final_scale_factor'],b['final_scale_factor'],recent,elapsed,remaining)
    steps=bounded_steps(recent,elapsed,remaining)
    plan.update(segment_steps=steps,measured_seconds=elapsed,recent_seconds=recent)
    plan['max_step']=first['final_coarse_step']+steps
    plan['allow_full_target_forecast']=plan.pop('allowed')
    save('timing.json',plan)
    if not steps:
        raise SystemExit('No launch: insufficient time for one bounded step')
    deck=make_deck((PARENT/'effective.nml').read_text(),idx,first['final_coarse_step'],steps)
    for d in (preflight,repeat):
        expected=deck.replace(' aout=0.020\n',' aout=1.1\n').replace(
            f" nstepmax={plan['max_step']}\n", f" nstepmax={first['final_coarse_step']+1}\n")
        expected=expected.replace(f" foutput={plan['max_step']}\n", ' foutput=1000000000\n')
        assert expected==(d/'effective.nml').read_text()
    Path('effective.nml').write_text(deck)
    save('reference.json',first)


def validate(parent,output,root,ref,summary,target,thermal=True,stop=None,prefix=None):
    sys.path.insert(0,str(Path.cwd()/'tests'))
    from check_qumond_cosmo_step import records
    log=(root/'rank_0.log').read_text() if prefix is None else prefix
    first=ref['final_coarse_step']
    last=summary['final_coarse_step']
    assert first<last<=first+LIMIT and last-first==summary['completed_steps']
    assert ref['final_scale_factor']<target
    reached=bool(summary['final_scale_factor']>=target)
    if not reached and last!=stop:
        raise AssertionError("neither target nor segment boundary")
    if stop is not None:
        assert last<=stop
    assert 'HDF5: streaming restore with saved Hilbert ownership' in log
    assert prefix is not None or 'Run completed' in log
    assert 'AGN checkpoint ledger restored' in log
    assert set(re.findall(r'RAR_COMPOSITE_MODEL_V1\s+([TF])',log))=={'T'}
    assert 'RAR_QUMOND_FFT_PRECOND_V1' in log
    clock,=records(log,'RAR_QUMOND_RESTART_CLOCK_V1',3)
    with h5py.File(parent,'r') as src,h5py.File(output,'r') as f:
        assert {'amr','gravity','hydro','coarse','domain','particles','sinks','header'}<=set(f)
        old=src['header'].attrs
        new=f['header'].attrs
        for k in ('ncpu','ndim','nboundary','boxlen','boxlen_ini','h0','omega_m','omega_l','omega_b','gamma',
                  'levelmin','nlevelmax','qumond_sync_schema','qumond_source_mode','qumond_force_enabled',
                  'qumond_mond_type','qumond_mu_type','qumond_accelerations','qumond_gas_only','qumond_initial_particle_level'):
            np.testing.assert_array_equal(old[k],new[k])
        def scalar(h,k):
            return np.asarray(h[k]).item()
        assert scalar(new,'ncpu')==16 and scalar(new,'qumond_sync_schema')==2
        assert scalar(old,'nstep_coarse')==first and scalar(new,'nstep_coarse')==last
        assert scalar(new,'qumond_source_generation')==last and scalar(new,'qumond_previous_step')==last-1
        assert scalar(old,'qumond_proper_time')<scalar(new,'qumond_proper_time')<math.inf
        np.testing.assert_allclose(clock,[first,scalar(old,'time'),scalar(old,'qumond_proper_time')],rtol=0,atol=1e-11)
        np.testing.assert_allclose([scalar(new,'aexp'),scalar(new,'time')],[summary['final_scale_factor'],summary['final_time']],rtol=0,atol=1e-11)
        assert (scalar(new,'aexp')>=target)==reached
        for k in ('dtold','dtnew'):
            dt=np.ravel(new[k])[7:13]
            assert dt.size==6 and np.isfinite(dt).all() and np.all(dt>0) and np.all(dt==dt[0])
        np.testing.assert_allclose(dt,summary['timesteps'][-1],rtol=0,atol=1.e-12)
        sums=np.zeros(18)
        volume=0.
        count=0
        minimum=math.inf
        for level in range(8,14):
            key=f'level_{level}'
            if key not in f['amr']:
                assert key not in f['hydro']
                continue
            flags=f['amr'][key]['son_flag']
            fields=[f['hydro'][key][f'uold_{k}'] for k in range(1,19)]
            assert all(v.shape==flags.shape for v in fields)
            for i in range(0,len(flags),262144):
                slab=slice(i,i+262144)
                son=flags[slab]
                assert np.isin(son,[0,1]).all()
                if np.all(son):
                    continue
                u=np.array([d[slab][son==0] for d in fields])
                assert np.isfinite(u).all() and np.min(u[0])>0 and np.min(u[5:])>=0
                e=u[4]-.5*(u[1:4]**2).sum(axis=0)/u[0]
                assert np.isfinite(e).all() and e.min()>0
                minimum=min(minimum,e.min())
                sums+=u.sum(axis=1)*8.**(-level)
                count+=e.size
                volume+=e.size*8.**(-level)
        assert volume==1 and count==summary['final_leaves']
    birth=records(re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',log),
                  'RAR_GLOBAL_INVENTORY_V1after_native_birth',33)
    np.testing.assert_array_equal(birth[:,0],np.arange(first,last))
    assert np.all(np.diff(birth[:,1])>0) and np.all(birth[:-1,1]<target)
    assert np.all(birth[:,2]==18) and not np.any(birth[:,[22,23,29,30,31]])
    assert birth[-1,24]==summary['stars'] and birth[-1,32]==summary['sinks']
    np.testing.assert_allclose(sums[[0,*range(5,18)]],birth[-1,[3,*range(8,21)]],rtol=1e-9,atol=1e-12)
    np.testing.assert_allclose(birth[:,[3,25,28]].sum(axis=1),
        ref['gas_mass']+ref['star_mass']+ref['sink_mass'],rtol=1e-9,atol=1e-12)
    generations=re.findall(r'RAR_QUMOND_SOURCE_GENERATION_V1\s+(\d+)\s+(\S+)\s+(\d+)',log)
    assert int(generations[0][2])==first and int(generations[-1][2])==last
    if thermal:
        visits={}
        for line in log.splitlines():
            if '[RAR_COOLING_LEVEL]' not in line:
                continue
            row={k:float(v) for k,v in re.findall(r'(\w+)=\s*(\S+)',line)}
            assert np.isfinite(list(row.values())).all() and row['nonfinite_cells']==0
            pair=int(row['step']),int(row['level'])
            assert pair not in visits and 8<=pair[1]<=13 and first<=pair[0]<last
            visits[pair]=row['leaf_updates']
        for row in birth:
            assert sum(n for (s,l),n in visits.items() if s==row[0])==row[21]
    return dict(first=first,last=last,target_reached=reached,leaf_count=count,minimum_endpoint_eint=minimum,
                mass=sums[0],aexp=summary['final_scale_factor'],thermal_visits_checked=thermal,
                scope='Phenomenological Group 434 pilot at inherited normalization; endpoint checks only.')



def snapshot(root, ref, index, target=TARGET, thermal=True):
    """Audit a dump against a complete log prefix without assuming clean shutdown."""
    sys.path.insert(0,str(Path.cwd()/'tests'))
    from check_qumond_cosmo_step import records
    prior=ref['index']
    name=f'{index:05d}'
    folder=root/f'output_{name}'
    data=folder/f'data_{name}.h5'
    marker=folder/'COMPLETE'
    assert not folder.is_symlink() and not marker.is_symlink() and not data.is_symlink()
    assert marker.read_text().strip()==name and 0<data.stat().st_size<=BUDGET
    full=(root/'rank_0.log').read_text()
    prefix,sep,tail=full.partition(f'HDF5 output: output_{name}/data_{name}.h5')
    assert sep and tail.lstrip().startswith('HDF5 output done.')
    field=records(prefix,'RAR_QUMOND_PUBLICATION_V1',10)
    end=records(prefix,'RAR_QUMOND_EVOLVE_END_V1',5)
    births=records(re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',prefix),
                    'RAR_GLOBAL_INVENTORY_V1after_native_birth',33)
    first=ref['final_coarse_step']
    epochs=np.arange(first,first+len(end))
    assert len(end)>0 and len(field)>=2*len(end)+1
    np.testing.assert_array_equal(end[:,0],epochs)
    np.testing.assert_array_equal(np.unique(field[:,0]),epochs)
    assert all(np.isfinite(x).all() for x in (field,end,births))
    assert abs(field[:,5:7]).max()<=1e-9 and abs(field[:,7]).max()<=1e-12
    assert np.all((end[:,3]>0)&(end[:,3]<=.085000000001))
    np.testing.assert_allclose(end[:,2]-end[:,1],end[:,3],rtol=0,atol=1e-11)
    np.testing.assert_allclose(end[:,1],np.r_[ref['final_time'],end[:-1,2]],rtol=0,atol=1e-11)
    np.testing.assert_allclose(field[[0,-1],1],[ref['final_time'],end[-1,2]],rtol=0,atol=1e-11)
    np.testing.assert_allclose(field[0,-1],ref['rms_force'][-1],rtol=5e-8,atol=0)
    assert field[0,2]==ref['final_leaves'] and births[0,1]>ref['final_scale_factor']
    last=first+len(end)
    counts=[int(x) for x in re.findall(r'(?m)^\s*(\d+)\s*$',(folder/f'header_{name}.txt').read_text())]
    assert len(counts)==5 and counts[1]==0 and counts[2]==births[-1,24] and counts[3]==births[-1,32]
    summary=dict(final_coarse_step=last,completed_steps=len(end),final_scale_factor=births[-1,1],
                 final_time=end[-1,2],timesteps=end[:,3],final_leaves=field[-1,2],stars=counts[2],sinks=counts[3])
    result=validate(root/f'output_{prior:05d}/data_{prior:05d}.h5',data,root,ref,summary,
                    target,thermal=thermal,stop=last,prefix=prefix)
    digest=hashlib.sha256()
    with data.open('rb') as stream:
        for chunk in iter(lambda:stream.read(8*1024**2),b''):
            digest.update(chunk)
    result.update(file=str(data),sha256=digest.hexdigest(),bytes=data.stat().st_size,
                  stars=counts[2],sinks=counts[3],index=index)
    return result


def audit(root):
    import contextlib
    import io
    sys.path[:0]=[str(Path.cwd()/'tests'),str(Path.cwd()/'provenance/tools')]
    from qumond_g434_sources import audit as check_run
    ref=load(root/'reference.json')
    plan=load(root/'timing.json')
    prior=ref['index']
    assert not list(root.glob('backup_*'))
    assert place((root/'approved_placement.txt').read_text())==place(Path('placement.txt').read_text())
    folders=sorted(root.glob('output_*'))
    assert 1<=len(folders)<=3
    assert [x.name for x in folders]==[f'output_{n:05d}' for n in range(prior,prior+len(folders))]
    clean=(root/'launch_status').is_file()
    results=[]
    for i,folder in enumerate(folders[1:],1):
        if not (folder/'COMPLETE').exists() and not clean and i==len(folders)-1:
            break
        item=snapshot(root,ref,prior+i)
        assert item['last']<=plan['max_step']
        if results:
            assert not results[-1]['target_reached'] and results[-1]['last']<item['last']
        results.append(item)
        save(f'snapshot_{prior+i:05d}.json',item)
    if not clean:
        save('result.json',dict(status='candidate_requires_restart_test' if results else 'no_complete_checkpoint',
                                snapshots=results))
        return
    assert (root/'launch_status').read_text().strip()=='SRUN_EXIT_ZERO'
    out=results[-1]
    assert out['target_reached'] or out['last']==plan['max_step']
    if len(results)==2:
        assert any('SIGNAL 10: Output will be written' in path.read_text() for path in root.glob('rank_*.log'))
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):
        check_run(root/'rank_0.log',root/'reference.json',expected_steps=plan['segment_steps'],
                  adaptive=True,target_scale=TARGET if out['target_reached'] else None,timestep_cap=.085)
    summary=json.loads(buf.getvalue())
    assert summary['final_coarse_step']==out['last'] and summary['final_scale_factor']==out['aexp']
    assert summary['final_leaves']==out['leaf_count']
    save('summary.json',summary)
    save('result.json',dict(status='target' if out['target_reached'] else 'segment',snapshots=results))


if __name__=='__main__':
    if sys.argv[1]=='prepare':
        prepare(Path(sys.argv[2]),Path(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]))
    elif sys.argv[1]=='audit':
        audit(Path(sys.argv[2]))
    else:
        raise SystemExit('unknown action')
