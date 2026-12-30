"""Measure the effect of summation order on frozen G451 gas momentum."""
import hashlib
import json
from math import fsum
from pathlib import Path
import sys

import h5py
import numpy as np


def read(path):
    return json.loads(path.read_text())


def inventory(folder, number, ranks, state, digests=None):
    """Group leaves by saved rank, increasing level, oct and child."""
    p=folder/f'data_{number}.h5'
    count=state['leaves']
    values=np.empty((3,count),dtype=np.float64)
    chunks=[[] for _ in range(ranks)]
    offset=0
    mass=energy=0.
    with h5py.File(p,'r') as f:
        h=f['header'].attrs
        assert h['ncpu'].item()==ranks and h['aexp'].item()==state['aexp']
        assert h['nstep_coarse'].item()==state['step'] and h['boxlen'].item()==1
        for level in range(8,21):
            key=f'level_{level}'
            if key not in f['amr']:
                continue
            def fetch(name):
                v=f[name][:]
                if digests is not None:
                    assert hashlib.sha256(v).hexdigest()==digests['/'+name]
                return v
            flag=fetch(f'amr/{key}/son_flag')
            leaf=flag==0
            size=int(leaf.sum())
            grids=f[f'amr/{key}/ngrid_per_cpu'][:]
            assert len(grids)==ranks and int(grids.sum())*8==len(leaf)
            edge=np.r_[0,grids.cumsum(dtype=np.int64)*8]
            counts=np.array([np.count_nonzero(leaf[a:b]) for a,b in zip(edge,edge[1:])])
            assert sum(counts)==size
            cut=offset
            for parts,n in zip(chunks,counts):
                if n: parts.append(slice(cut,cut+n))
                cut+=n
            assert cut==offset+size
            for j in range(1,6):
                field=fetch(f'hydro/{key}/uold_{j}')[leaf]
                assert field.dtype==np.dtype('float64') and np.isfinite(field).all()
                # Multiplication by cell volume is exact for the occupied levels.
                field*=2.**(-3*level)
                if j==1: mass+=float(field.sum())
                elif j==5: energy+=float(field.sum())
                else: values[j-2,offset:cut]=field
            offset=cut
    assert offset==count and energy>0
    np.testing.assert_allclose(mass,state['gas_mass_box'],rtol=1.e-12,atol=0)
    # A fixed linear reduction of the local sums is used for both methods.
    # This does not assume any particular MPI library's collective tree.
    result=dict(ranks=ranks,leaves=count,mass=mass,energy=energy,
                sequential=[],pairwise=[],fsum=[],sum_absolute=[])
    for v in values:
        sequential=[]
        pairwise=[]
        for parts in chunks:
            if not parts: continue
            local=np.concatenate([v[s] for s in parts])
            pairwise.append(local.sum(dtype=np.float64))
            np.add.accumulate(local,out=local)
            sequential.append(local[-1])
        result['sequential'].append(float(np.add.accumulate(sequential)[-1]))
        result['pairwise'].append(float(np.add.accumulate(pairwise)[-1]))
        result['fsum'].append(fsum(memoryview(v)))
        result['sum_absolute'].append(float(np.abs(v).sum()))
    return result


def compare(base,trial):
    np.testing.assert_array_equal(base['fsum'],trial['fsum'])
    np.testing.assert_allclose(base['sum_absolute'],trial['sum_absolute'],rtol=1e-12,atol=0)
    np.testing.assert_allclose([base['mass'],base['energy']],[trial['mass'],trial['energy']],rtol=1e-12,atol=0)
    pairs={}
    for mode in ('sequential','pairwise','fsum'):
        a,b=(np.array(item[mode]) for item in (base,trial))
        err=np.abs(b-a)
        pairs[mode]=dict(absolute=err.tolist(),relative=(err/np.abs(a)).tolist(),
                         failed_axes=np.flatnonzero(~np.isclose(b,a,rtol=1e-7,atol=1e-25)).tolist(),
                         norm_over_energy=float(np.linalg.norm(err)/np.sqrt(2*base['mass']*base['energy'])))
    return pairs


def main(name):
    root=Path(name)
    state=read(root/'summary.json')
    number='0000'+name[1]
    old={'q':16,'l':8}[name[0]]
    assert state['model']==name[0] and not state['active_stars'] and not state['sinks']
    packs=sorted(root.glob('pack_*'))
    assert len(packs)==(2 if name[1]=='3' else 1)
    hashes=read(packs[0]/'fields.json')
    base=inventory(root/'original',number,old,state,hashes)
    report=dict(model=name[0],step=state['step'],redshift=state['redshift'],original=base,
                cancellation_ratio=(np.array(base['sum_absolute'])/np.abs(base['fsum'])).tolist(),trials={})
    for pack in packs:
        meta=read(pack/'layout.json')
        assert read(pack/'fields.json')==hashes
        assert (pack/'original').samefile(root/'original')
        assert meta['model']==name[0] and meta['original']==old and meta['step']==state['step']
        trial=inventory(pack/f'output_{number}',number,meta['ranks'],state)
        report['trials'][pack.name]=dict(counts=trial,differences=compare(base,trial))
        print(name,meta['ranks'],report['trials'][pack.name]['differences']['sequential'],flush=True)
    (root/'order.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    assert not sys.flags.optimize and sys.argv[1] in ('l3','q3','q4')
    main(sys.argv[1])
