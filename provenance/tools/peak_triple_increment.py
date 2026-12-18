"""Three-way acceleration differences on identical unrefined L14 paths."""
import json
import sys
from pathlib import Path
import h5py
import numpy as np
from peak_common_increment import domain, load_leaves, measure, physical_units, M_PER_KPC


def align_all(data):
    first=np.maximum.reduce([x for f,m,x in data])
    last=np.minimum.reduce([x+m.shape for f,m,x in data])
    assert np.all(last>first)
    depth=None
    fields=[]
    for f,m,x in data:
        sl=tuple(slice(i,j) for i,j in zip(first-x,last-x))
        fields.append(f[(slice(None),)+sl])
        d=domain(f,m)[sl]
        depth=d.copy() if depth is None else np.minimum(depth,d)
    return *fields,depth


def decompose(q,l,n,depth,sep):
    ql=measure(q,l,depth,sep)
    qn=measure(q,n,depth,sep,'baryonic_newton')
    nl=measure(n,l,depth,sep)
    out={}
    for k in ql:
        a,b,c=ql[k],qn[k],nl[k]
        assert a['pairs']==b['pairs']==c['pairs']
        q0,l0,n0=a['q_rms'],a['reference_rms'],c['q_rms']
        np.testing.assert_allclose([q0,l0,n0],[b['q_rms'],c['reference_rms'],b['reference_rms']],atol=0,rtol=1e-12)
        # (Q-L) = (Q-N) + (N-L), including covariance.
        ql0=a['cosine']*q0*l0
        qn0=b['cosine']*q0*n0
        nl0=c['cosine']*n0*l0
        mismatch=q0*q0+l0*l0-2*ql0
        change=q0*q0+n0*n0-2*qn0
        baseline=n0*n0+l0*l0-2*nl0
        cross=2*(qn0-ql0-n0*n0+nl0)
        assert min(change,baseline)>0 and mismatch>=0
        np.testing.assert_allclose(mismatch,change+baseline+cross,rtol=1e-10,atol=1e-14*l0*l0)
        cos=cross/(2*np.sqrt(change*baseline))
        assert abs(cos)<=1+1e-10
        out[k]=dict(pairs=a['pairs'],rms_ms2=dict(q=q0,l=l0,n=n0),
                    q_over_l=q0/l0,q_over_n=q0/n0,n_over_l=n0/l0,
                    q_l_cosine=a['cosine'],q_n_cosine=b['cosine'],n_l_cosine=c['cosine'],
                    squared_normalized=dict(q_minus_l=mismatch/l0**2,q_minus_n=change/l0**2,
                        n_minus_l=baseline/l0**2,cross=cross/l0**2),response_cosine=cos)
    return out


def control():
    x=np.indices((32,32,32),dtype=float)
    data=[]
    for i,scale in enumerate([3.,2.,1.]):
        origin=np.array([i,0,0])
        f=scale*(x+origin[:,None,None,None])+11*i
        m=np.ones(f.shape[1:],bool)
        m[12+i,12,12]=False
        data.append((f,m,origin))
    q,l,n,d=align_all(data)
    assert d.shape==(30,32,32) and np.count_nonzero(d==0)==3
    for sep in (1,4,16):
        for row in decompose(q,l,n,d,sep).values():
            np.testing.assert_allclose([row['q_over_l'],row['q_over_n'],row['response_cosine']],[1.5,3.,-1.])
            v=row['squared_normalized']
            np.testing.assert_allclose([v[k] for k in ('q_minus_l','q_minus_n','n_minus_l','cross')],[.25,1.,.25,-1.])
    return dict(test=True)


def run(estimator=decompose):
    data=[]
    meta={}
    for branch in ('q','l','n'):
        path=Path(branch,'output_00001/data_00001.h5')
        f,m,x,a=load_leaves('l' if branch=='l' else 'q',path)
        with h5py.File(path) as h:
            def attr(key):
                return np.asarray(h['header'].attrs[key]).item()
            units=physical_units(path,a,attr('boxlen_ini'),attr('h0'),attr('omega_m'))
        f*=units.box_kpc*M_PER_KPC/units.time_seconds**2
        data.append((f,m,x))
        meta[branch]=dict(aexp=a,dx_kpc=units.box_kpc/16384,tagged=int(m.sum()))
    np.testing.assert_allclose([v['dx_kpc'] for v in meta.values()],meta['q']['dx_kpc'],rtol=1e-8,atol=0)
    q,l,n,d=align_all(data)
    return dict(metadata=meta,cells={str(k):int((d>=k).sum()) for k in (1,3,6)},
                increments={str(s):estimator(q,l,n,d,s) for s in (1,4,16)})


if __name__ == "__main__":
    assert sys.argv[1] in ('test','triple')
    result=control()
    if sys.argv[1]=='triple':
        result=run()
        assert len(result['increments'])==3 and result['cells']['6']>0
    print(json.dumps(result,indent=2,allow_nan=False))
