"""Measure the same QUMOND gas update with native and independent wide sums."""
from decimal import Decimal, localcontext
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np

from check_qumond_cosmo_step import records
from zoom_resume import overlap

STEP = 621
TAGS = ('before_native_return','after_native_return','after_native_birth')
CHECKPOINT = Path('output_00004/data_00004.h5')


def gas(text, tag):
    log = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',text)
    rows = records(log,'RAR_GLOBAL_INVENTORY_V1'+tag,34)
    row, = rows[rows[:,0]==STEP]
    assert np.isfinite(row).all() and row[2]==19 and not row[23:].any()
    assert min(row[3],row[7],row[21],row[22])>0
    return row


def high_precision(n):
    # The production binary emits 19 integrated fluid components per rank
    # in selected_real_kind(30). Keep their decimal digits through the sum.
    total = [[Decimal(0) for _ in range(19)] for _ in range(2)]
    with localcontext() as ctx:
        ctx.prec=64
        for rank in range(n):
            text=Path(f'rank_{rank}.log').read_text()
            lines=text.split('RAR_RETURN_WIDE_V1')[1:]
            assert len(lines)==2
            for k,line in enumerate(lines):
                words=line.splitlines()[0].split()
                assert words[:3]==[TAGS[k],str(rank+1),str(STEP)] and len(words)==22
                for i,x in enumerate(words[3:]):
                    value=Decimal(x.replace('D','E'))
                    assert value.is_finite()
                    total[k][i]+=value
    # This step has no stars in either arm.
    assert total[0]==total[1]
    return list(map(str,total[0]))


def difference(a,b):
    # Keep exactly the production component tolerance and report every miss.
    x,y=(np.asarray(obj,dtype=float) for obj in (a,b))
    assert x.shape==y.shape and np.isfinite([x,y]).all()
    delta=y-x
    assert np.all(x[1:4]!=0)
    return dict(failed_fields=(1+np.flatnonzero(~np.isclose(y,x,rtol=1e-7,atol=1e-25))).tolist(),
                momentum_absolute=np.abs(delta[1:4]).tolist(),
                momentum_relative=np.abs(delta[1:4]/x[1:4]).tolist(),
                normalized=float(np.linalg.norm(delta[1:4])/np.sqrt(2*x[0]*x[4])))


def measure(n, writer=None):
    if writer is None:
        writer = n
    with h5py.File(CHECKPOINT,'r') as f:
        h=f['header'].attrs
        assert h['ncpu'].item()==writer and h['nstep_coarse'].item()==h['qumond_source_generation'].item()==STEP
        assert h['nvar'].item()==19 and h['levelmin'].item()==8 and h['nlevelmax'].item()==20
        assert f['particles'].attrs['npart_total'].item()==f['sinks'].attrs['nsink'].item()==0
        saved=[h['time'].item(),h['qumond_proper_time'].item()]
    old=Path('historical.log').read_text()
    log=Path('rank_0.log').read_text()
    if writer == n:
        assert 'HDF5: streaming restore with saved Hilbert ownership' in log
    else:
        np.testing.assert_array_equal(records(log, 'RAR_QUMOND_REPARTITION_V1', 2), [[writer,n]])
        assert 'HDF5: grid-balanced Hilbert bound_key rebuilt for ncpu=' in log
        assert 'Variable-ncpu restart block done, entering time step' in log
    for key in ('STELLAR_SOURCE_RESTART_IDENTITY_PASS','RAR_QUMOND_FFT_PRECOND_V1','Run completed',
                'HDF5 particle restore done.'):
        assert key in log
    np.testing.assert_allclose(records(log,'RAR_QUMOND_RESTART_CLOCK_V1',3),[[STEP,*saved]],rtol=1e-13,atol=1e-12)
    steps=records(log,'RAR_QUMOND_EVOLVE_END_V1',5)
    assert steps.shape==(1,5) and steps[0,0]==STEP and abs(steps[0,3]-.0425)<1e-12
    original=records(old,'RAR_QUMOND_EVOLVE_END_V1',5)
    np.testing.assert_allclose(steps,original[original[:,0]==STEP],rtol=1e-10,atol=1e-13)
    fields=records(log,'RAR_QUMOND_PUBLICATION_V1',10)
    assert np.isfinite(fields).all() and fields[0,2]==48559365 and (fields[:,0]==STEP).all()
    assert np.max(np.abs(fields[:,5:7]))<=1e-9 and np.max(np.abs(fields[:,7]))<=1e-12
    # The continuous run already held the start field. Compare the remaining solves.
    ref=records(old,'RAR_QUMOND_PUBLICATION_V1',10)
    ref=ref[ref[:,0]==STEP]
    assert fields.shape==(len(ref)+1,10)
    np.testing.assert_allclose(fields[1:,:3],ref[:,:3],rtol=0,atol=1e-11)
    np.testing.assert_allclose(fields[1:,9],ref[:,9],rtol=1e-7,atol=0)
    native={}
    changes={}
    for label in TAGS:
        a,b=gas(old,label),gas(log,label)
        np.testing.assert_allclose(b[:3],a[:3],rtol=1e-11,atol=0)
        np.testing.assert_array_equal(a[22:],b[22:])
        native[label]=b[3:22].tolist()
        changes[label]=difference(a[3:22],b[3:22])
    try:
        overlap('q',old,log,CHECKPOINT)
        accepted=True
    except AssertionError:
        if not changes[TAGS[0]]['failed_fields']:
            raise
        accepted=False
    wide=high_precision(n)
    return dict(ranks=n,step=STEP,native=native,wide=wide,original_comparison=changes,
                production_overlap_passed=accepted,eligible_for_production=False,
                native_vs_wide=difference(wide,native[TAGS[0]]),fields=fields.tolist(),
                max_residual=float(np.max(abs(fields[:,5:7]))))


def compare():
    a,b=[json.loads(Path(f'{n}/measurement.json').read_text()) for n in (16,64)]
    assert a['ranks']==16 and b['ranks']==64 and a['step']==b['step']==STEP
    x,y=(np.array(v['fields']) for v in (a,b))
    np.testing.assert_allclose(x[:,:3],y[:,:3],rtol=0,atol=1e-11)
    return dict(native={k:difference(a['native'][k],b['native'][k]) for k in TAGS},
                wide=difference(a['wide'],b['wide']),
                max_force_rms_change=float(np.max(abs(y[:,9]/x[:,9]-1))),
                overlap_with_production=[v['production_overlap_passed'] for v in (a,b)],
                eligible_for_production=False)


if __name__=='__main__':
    assert not sys.flags.optimize and sys.argv[1] in ('16','64','compare')
    result=compare() if sys.argv[1]=='compare' else measure(int(sys.argv[1]))
    print(json.dumps(result,indent=2,allow_nan=False))
