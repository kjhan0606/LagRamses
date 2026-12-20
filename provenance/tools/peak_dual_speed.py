"""Compare the first eight steps and match predicted endpoint samples to native leaves."""
import json
import re
import sys
from pathlib import Path
import h5py
import numpy as np
from check_qumond_cosmo_step import records
from lcdm_g205_spatial_refinement_z49 import cell_keys, grid_parent_coordinates

def log(folder):
    s=Path(folder,'rank_0.log').read_text()
    assert 'Run completed' in s
    return re.sub(r'RAR_GLOBAL_INVENTORY_V([12])\s*',r'RAR_GLOBAL_INVENTORY_V\1',s)

quadratic=sys.argv[1:]==['--quadratic']
trial_dir=Path('.') if quadratic else Path('trial')
ref,new=map(log,('ref',trial_dir))
if quadratic:
    assert 'RAR_QUMOND_QUADRATIC_GUESS_V1' not in ref
    used=records(new,'RAR_QUMOND_QUADRATIC_GUESS_V1',3)
    np.testing.assert_array_equal(used[:,0],[0,0,1,2,3,4,5,6,7])
    np.testing.assert_array_equal(used[:3,1:],0)
    np.testing.assert_array_equal(used[3:,1:],1)
    linear=records(ref,'RAR_QUMOND_SECANT_GUESS_V1',4)
    np.testing.assert_allclose(linear[:9],records(new,'RAR_QUMOND_SECANT_GUESS_V1',4),rtol=0,atol=1e-11)
else:
    assert not sys.argv[1:] and 'RAR_QUMOND_SECANT_GUESS_V1' not in ref
guesses=records(new,'RAR_QUMOND_SECANT_GUESS_V1',4)
np.testing.assert_array_equal(guesses[:,0],[0,0,1,2,3,4,5,6,7])
np.testing.assert_allclose(guesses[:2,2:],0,atol=0)
np.testing.assert_allclose(guesses[2:,2:],1,rtol=1e-10)

def pair(tag,n):
    a,b=[records(s,tag,n) for s in (ref,new)]
    a=a[a[:,0]<8]
    assert a.shape==b.shape and len(b)>0 and np.isfinite(b).all()
    np.testing.assert_array_equal(a[:,0],b[:,0])
    return a,b

end,trial=pair('RAR_QUMOND_EVOLVE_END_V1',5)
np.testing.assert_array_equal(trial[:,0],np.arange(8))
np.testing.assert_allclose(end,trial,atol=1e-13,rtol=1e-10)
p,q=pair('RAR_QUMOND_PUBLICATION_V1',10)
np.testing.assert_allclose(p[:,:3],q[:,:3],rtol=0,atol=1e-11)
np.testing.assert_array_equal(p[:3,3:5],q[:3,3:5])
assert np.max(abs(q[:,5:7]))<=1.e-9 and np.max(abs(q[:,7]))<=1.e-12
np.testing.assert_allclose(p[:,9],q[:,9],rtol=1e-7,atol=0)
a,b=pair('RAR_GLOBAL_INVENTORY_V1after_native_birth',34)
assert len(a)==8 and not b[:,23:].any()
np.testing.assert_allclose(a,b,atol=1e-25,rtol=1e-7)
def costs(s):
    times=np.array(re.findall(r'Time elapsed since last coarse step:\s*([.0-9]+) s',s),float)
    assert len(times)>=8 and np.all(times>0)
    return times[:8]
x,y=costs(ref),costs(new)
# The first two intervals in the quadratic trial still use the control guess.
start=2 if quadratic else 1
def counts(v):
    return np.stack([v[v[:,0]==i,3:5].sum(0) for i in range(8)])
ij,kl=counts(p),counts(q)
result=dict(reference_iterations=ij.tolist(),trial_iterations=kl.tolist(),
            reference_seconds=x.tolist(),trial_seconds=y.tolist(),
            time_ratio=float(y[start:].sum()/x[start:].sum()),
            iteration_ratio=float(kl[start:].sum()/ij[start:].sum()),
            max_force_rms_change=float(abs(q[:,9]/p[:,9]-1).max()),
            max_residual=float(abs(q[:,5:7]).max()),levels={})
if quadratic:
    assert np.all(b[:,7]>0) and not a[:,23:].any()
    np.testing.assert_array_equal(ij[:2],kl[:2])
    assert np.all(q[:,2]==47607589)
    result.update(first_timed_step=start,quadratic=used.tolist())
    for label in ('before_native_return','after_native_return','before_native_seed',
                  'after_native_seed','before_native_birth'):
        control,candidate=pair('RAR_GLOBAL_INVENTORY_V1'+label,34)
        assert len(candidate)==8 and not candidate[:,23:].any() and np.all(candidate[:,7]>0)
        np.testing.assert_allclose(control,candidate,rtol=1e-7,atol=1e-25)
    for phase in ('before','after'):
        rows=records(new,'RAR_GLOBAL_INVENTORY_V2'+phase+'_cooling',36)
        assert np.isfinite(rows).all() and np.all(rows[:,4]==19)
        for i in range(8):
            np.testing.assert_array_equal(np.sort(rows[rows[:,0]==i,3]),np.arange(8,23))
samples=[]
for rank in range(16):
    rows=records((trial_dir/f'rank_{rank}.log').read_text(),'RAR_QUMOND_GUESS_SAMPLE_V1',13)
    block=rows[(rows[:,0]==7)&(rows[:,1]==8)]
    assert 0<len(block)<=256 and np.isfinite(block).all()
    samples.append(block)
sample=np.vstack(samples)
np.testing.assert_allclose(sample[:,2],trial[-1,2],atol=1e-11,rtol=0)
with h5py.File('ref/output_00001/data_00001.h5') as h:
    assert np.asarray(h['header'].attrs['nstep_coarse']).item()==8
    assert np.asarray(h['header'].attrs['qumond_source_generation']).item()==8
    np.testing.assert_allclose(np.asarray(h['header'].attrs['time']).item(),trial[-1,2],rtol=0,atol=1e-11)
    for level in range(8,15):
        data=sample[sample[:,3]==level]
        if not len(data):continue
        key=f'level_{level}'
        amr=h['amr'][key]
        n=2**level
        xyz=data[:,4:7]*n-.5
        cell=np.rint(xyz).astype(int)
        np.testing.assert_allclose(cell,xyz,atol=1e-7,rtol=0)
        assert len(np.unique(cell_keys(cell,n)))==len(data)
        parents=grid_parent_coordinates(np.column_stack([amr[f'xg_{j}'][:] for j in (1,2,3)]),level)
        keys=cell_keys(parents,n//2)
        order=np.argsort(keys)
        index=order[np.searchsorted(keys[order],cell_keys(cell//2,n//2))]
        np.testing.assert_array_equal(parents[index],cell//2)
        rows=index*8+(cell%2)@np.array([1,2,4])
        assert not amr['son_flag'][:][rows].any()
        density=h['hydro'][key]['uold_1'][:][rows]
        field=np.column_stack([h['gravity'][key][f'f_{j}'][:][rows] for j in (1,2,3)])
        d=float(np.max(abs(data[:,7]/density-1)))
        e=float(np.linalg.norm(data[:,10:]-field)/np.linalg.norm(field))
        assert d<1e-7 and e<1e-6,(level,d,e)
        result['levels'][level]=dict(count=len(data),density_max=d,relative_force_l2=e)
assert 8 in result['levels'] and 14 in result['levels']
assert sum(v['count'] for v in result['levels'].values())==len(sample)
print(json.dumps(result,indent=2,allow_nan=False))
