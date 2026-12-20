"""Compare global observables in the first restarted step with the continuous zoom."""
from pathlib import Path
import re
import json
import sys
import h5py
import numpy as np
from check_qumond_cosmo_step import records

def log(path):
    s=Path(path).read_text()
    assert 'Run completed' in s and 'FFTW3 CPU direct Poisson solver enabled' in s
    return re.sub(r'RAR_GLOBAL_INVENTORY_V([12])\s*',r'RAR_GLOBAL_INVENTORY_V\1',s)

ref=log('reference.log')
new=log('rank_0.log')
assert sys.argv[1:] in ([], ['--sequential-cloud'], ['--native-cloud'], ['--newtonian'], ['--native-p3'])
newton=sys.argv[1:]==['--newtonian']
mode=127 if sys.argv[1:] and not newton else 63
deep=sys.argv[1:]==['--native-p3']
native=deep or sys.argv[1:]==['--native-cloud']
birth_level=22 if deep else 14
width=2.**(1-birth_level)
if deep:
    assert 'STELLAR_SOURCE_RESTART_IDENTITY_PASS' in new
    for text in (ref,new):
        assert re.search(r'RAR_EARLY_GAS_REFINE up to level\s+22\b',text)
if mode == 127 and not native:
    receipt=Path('verified_empty_cloud.txt').read_text().split()
    assert receipt[:3] == ['127', '8', '16'] and len(receipt) == 8
    assert re.findall(r'RAR_QUMOND_LEGACY_EMPTY_V1\s+([0-9a-f]{64})',new)==[receipt[-1]]
    widths=re.findall(r'RAR_QUMOND_CLOUD_V1 CUBE_TOPHAT COMOVING_CODE\s+(\S+)\s+(\S+)',new)
    np.testing.assert_array_equal(np.asarray(widths,float), [[width,width]])
    np.testing.assert_array_equal(np.asarray(receipt[5:7],float), [width,width])
if native:
    assert 'RAR_QUMOND_LEGACY_EMPTY_V1' not in new
    for text in (ref,new):
        widths=re.findall(r'RAR_QUMOND_CLOUD_V1 CUBE_TOPHAT COMOVING_CODE\s+(\S+)\s+(\S+)',text)
        np.testing.assert_array_equal(np.asarray(widths,float), [[width,width]])
assert 'HDF5: streaming restore with saved Hilbert ownership' in new
for name in ('AMR','hydro','poisson'):
    assert f'HDF5 {name} restore done.' in new
clock=records(new,'RAR_QUMOND_RESTART_CLOCK_V1',3)
with h5py.File('output_00001/data_00001.h5') as h:
    def attr(k):
        return np.asarray(h['header'].attrs[k]).item()
    assert attr('qumond_source_mode')==mode and attr('qumond_birth_level')==birth_level
    if deep:
        assert attr('rar_early_gas_level')==22 and attr('rar_early_gas_cut')==.5
        assert attr('qumond_initial_particle_level')==14 and attr('qumond_force_enabled')==1
        assert attr('qumond_sync_schema')==2 and attr('ncpu')==16 and attr('qumond_previous_step')==7
    if newton:
        assert attr('qumond_force_enabled')==0 and attr('qumond_previous_step')==7
        assert attr('qumond_sync_schema')==2 and attr('ncpu')==16
        np.testing.assert_allclose(attr('aexp'),.01007596192292711,atol=0,rtol=1e-11)
    if native:
        for key in ('schema','units','kernel'):
            assert attr('qumond_cloud_'+key)==1
        assert attr('qumond_particle_cloud_width')==attr('qumond_sink_cloud_width')==width
        assert attr('qumond_cloud_boxlen')==1.
        np.testing.assert_allclose(attr('aexp'),.01007596192292711,atol=0,rtol=1e-11)
    assert attr('nstep_coarse')==attr('qumond_source_generation')==8
    np.testing.assert_allclose(clock,[[8,attr('time'),attr('qumond_proper_time')]],atol=1e-12,rtol=1e-13)

def paired(tag,n):
    a,b=[records(s,tag,n) for s in (ref,new)]
    assert np.isfinite(b).all() and (b[:,0]==8).all()
    a=a[a[:,0]==8]
    assert a.shape==b.shape and len(b)>0
    return a,b

a,b=paired('RAR_QUMOND_EVOLVE_END_V1',5)
assert len(b)==1
np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-13)
np.testing.assert_allclose(b[0,1:4],[clock[0,1],clock[0,1]+.0425,.0425],rtol=0,atol=1e-11)
p=records(new,'RAR_QUMOND_PUBLICATION_V1',10)
q=records(ref,'RAR_QUMOND_PUBLICATION_V1',10)
if newton:
    for text,fields in ((ref,q),(new,p)):
        assert re.search(r'RAR_COMPOSITE_MODEL_V1\s+F\s+0\b',text)
        assert np.all(fields[:,4]==0) and np.all(fields[:,9]>0)
assert len(p)>=3 and np.isfinite(p).all() and (p[:,0]==8).all()
assert abs(p[:,5:7]).max()<=1e-9 and abs(p[:,7]).max()<=1e-12
np.testing.assert_allclose(p[[0,-1],1],b[0,1:3],rtol=0,atol=1e-11)
expected=q[[np.flatnonzero(q[:,0]==7)[-1],-1]]
np.testing.assert_array_equal(p[[0,-1],2],expected[:,2])
rms=p[[0,-1],9]
np.testing.assert_allclose(rms,expected[:,9],rtol=1e-7,atol=0)
errors={}
for label in ('before_native_return','after_native_return','before_native_seed','after_native_seed',
              'before_native_birth','after_native_birth','before_cooling','after_cooling'):
    heat=label.endswith('cooling')
    x,y=paired('RAR_GLOBAL_INVENTORY_V'+('2' if heat else '1')+label,36 if heat else 34)
    if heat:
        np.testing.assert_array_equal(np.sort(y[:,3]),np.arange(8,birth_level+1))
        np.testing.assert_array_equal(y[:,3],x[:,3])
    else:
        assert len(y)==1
    offset=2 if heat else 0
    assert (y[:,2+offset]==19).all() and not y[:,23+offset:].any()
    np.testing.assert_array_equal(y[:,22+offset],x[:,22+offset])
    scale=np.maximum(abs(x),1e-18)
    residual=abs(x-y)/scale
    errors[label]=float(residual.max())
    np.testing.assert_allclose(x,y,rtol=1e-7,atol=1e-25)
print(json.dumps(dict(source_mode=mode,restart_clock=clock.tolist(),end=b.tolist(),force_rms=rms.tolist(),
    force_relative_change=(rms/expected[:,9]-1).tolist(),max_residual=float(abs(p[:,5:7]).max()),
    inventory_relative_errors=errors,leaves=int(p[-1,2])),indent=2,allow_nan=False))
