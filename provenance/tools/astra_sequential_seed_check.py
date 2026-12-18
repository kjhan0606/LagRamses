"""Audit the sequential QUMOND source boundary and its live checkpoint."""
from pathlib import Path
import json
import re
import sys

import h5py
import numpy as np
sys.path.insert(0,str(Path.cwd()/'tests'))
from check_qumond_cosmo_step import records

close=np.testing.assert_allclose
equal=np.testing.assert_array_equal


def inspect(name, first):
    d=Path(name)
    files=sorted(d.glob('rank_*.log'))
    assert len(files)==(1 if name=='serial' else 4)
    log=(d/'rank_0.log').read_text()
    assert 'Run completed' in log and 'RAR_BIRTH_MASK slot=19' in log
    steps=np.arange(first,8)
    if first:
        assert 'HDF5: streaming restore with saved Hilbert ownership' in log
        assert 'AGN checkpoint ledger restored' in log
        clock,=records(log,'RAR_QUMOND_RESTART_CLOCK_V1',3)
        with h5py.File('continuous/output_00001/data_00001.h5') as f:
            header=f['header'].attrs
            close(clock,[4,np.asarray(header['time']).item(),np.asarray(header['qumond_proper_time']).item()],rtol=0,atol=1e-11)
    inv=re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',log)
    def gas(tag):
        r=records(inv,'RAR_GLOBAL_INVENTORY_V1'+tag,34)
        equal(r[:,0],steps)
        equal(r[:,2],19)
        equal(r[:,[23,24,31,32]],0)
        close(r[:,28],r[:,29],rtol=1e-10,atol=0)
        return r
    before=gas('before_native_return')
    pre=gas('before_native_seed')
    post=gas('after_native_seed')
    end=gas('after_native_birth')
    equal(pre[:,33],before[:,33])
    equal(post[:,33],end[:,33])
    equal(post[:-1,33],before[1:,33])
    assert np.all(np.isin(post[:,33]-pre[:,33],[0,1]))
    born=records(log,'RAR_SEQUENTIAL_SEED_V1',5)
    sites=records(log,'RAR_SEQUENTIAL_SITE_V1',7)
    epochs=steps[post[:,33]>pre[:,33]]
    equal(born[:,0],epochs)
    equal(sites[:,0],epochs)
    equal(born[:,1],pre[epochs-first,33])
    equal(born[:,2],post[epochs-first,33])
    equal(born[:,3],born[:,2])
    assert np.all(born[:,4]>0) and np.all(sites[:,1]>=5) and np.all(sites[:,2]>=1)
    birth=np.zeros(len(steps))
    birth[epochs-first]=born[:,4]
    close(post[:,29]-pre[:,29],birth,atol=2e-21,rtol=1e-11)
    close(pre[:,3]-post[:,3],birth,atol=2e-14,rtol=0)
    event=np.concatenate([records(f.read_text(),'RAR_NATIVE_SINK_ACCRETION_V1',52) for f in files])
    assert len(event) and np.all(np.isin(event[:,0],steps))
    equal(event[:,4],19)
    assert np.all(event[:,7:9]>=0) and np.all(event[:,3]>=1)
    assert np.all(event[:,3]<=before[event[:,0].astype(int)-first,33])
    close(event[:,8],event[:,7]*(1-event[:,9]),rtol=1e-10,atol=1e-30)
    gross=np.array([event[event[:,0]==k,7].sum() for k in steps])
    net=np.array([event[event[:,0]==k,8].sum() for k in steps])
    close(pre[:,29]-before[:,29],net,atol=2e-21,rtol=1e-8)
    mass=end[:,[3,26,29]].sum(axis=1)+np.cumsum(gross-net)
    drift=mass-before[0,[3,26,29]].sum()
    assert np.abs(drift).max()<2e-11
    if first==0:
        assert len(born)>=2 and born[1,0]<4 and before[0,33]==0
        assert not np.any(gross[:int(epochs[0])+1])
        assert np.any((event[:,0]==epochs[1])&(event[:,3]==1)&(event[:,7]>0))
        assert np.any((event[:,0]>epochs[1])&(event[:,3]==2)&(event[:,7]>0))
    field=records(log,'RAR_QUMOND_PUBLICATION_V1',10)
    assert abs(field[:,5:7]).max()<=1e-9 and abs(field[:,7]).max()<=1e-12
    src=records(log,'RAR_NATIVE_SINK_SOURCE_V1',7)
    close(src[:,4],src[:,5],rtol=1e-10,atol=0)
    equal(src[-1,2],post[-1,33])
    close(src[-1,4],post[-1,29],rtol=1e-10,atol=0)
    return dict(sites=sites.tolist(),births=born.tolist(),gas=end[:,3].tolist(),
                stars=end[:,25].tolist(),counts=end[:,33].tolist(),mass=end[:,29].tolist(),
                gross=gross.tolist(),net=net.tolist(),max_drift=float(abs(drift).max()),
                donor_rows=len(event),max_residual=float(abs(field[:,5:7]).max()))


if __name__=='__main__':
    report={m:inspect(m,4 if m=='resume' else 0) for m in ('continuous','serial','resume')}
    reference=report['continuous']
    for m,offset in [('serial',0),('resume',4)]:
        for key in ('stars','counts','gas','mass','gross','net'):
            close(report[m][key],reference[key][offset:],rtol=1e-7,atol=1e-21,err_msg=m+' '+key)
        for key in ('sites','births'):
            close(report[m][key],[x for x in reference[key] if x[0]>=offset],rtol=1e-7,atol=1e-21)
    with h5py.File('continuous/output_00001/data_00001.h5') as a,h5py.File('continuous/output_00002/data_00002.h5') as b:
        for f,step in [(a,4),(b,8)]:
            n=int(reference['counts'][step-1])
            equal(f['sinks/idsink'][:],np.arange(1,n+1))
            close(f['sinks/msink'][:].sum(),reference['mass'][step-1],rtol=1e-10,atol=0)
    print(json.dumps(report,indent=2,allow_nan=False))
