"""Separate constant gradients from spatial variations of acceleration increments."""
import sys
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import minimum_filter1d
from peak_triple_increment import run, control

labels='qln'


def moments(fields,d,s):
    # Per-axis means fit the best constant 3x3 gradient for this separation.
    # Bin whole paths by minimum distance from missing leaves.
    count=np.zeros((3,3),dtype=np.int64)
    sums=np.zeros((3,3,3,3))
    gram=np.zeros((3,3,3,3))
    for axis in range(3):
        n=d.shape[axis]-s
        a=(s+1)//2
        depth=np.moveaxis(minimum_filter1d(d,s+1,axis=axis,mode='constant'),axis,0)[a:a+n]
        shifted=[np.moveaxis(f,axis+1,1) for f in fields]
        for start in range(0,n,6):
            stop=min(start+6,n)
            cut=depth[start:stop]
            for j,(low,high) in enumerate(((1,3),(3,6),(6,np.inf))):
                use=cut>=low
                if j<2: use &= cut<high
                if not use.any(): continue
                u=np.stack([f[:,start+s:stop+s][:,use]-f[:,start:stop][:,use] for f in shifted])
                assert np.isfinite(u).all()
                count[j,axis]+=u.shape[-1]
                sums[j,axis]+=u.sum(axis=-1)
                flat=u.reshape(3,-1)
                gram[j,axis]+=flat@flat.T
    for j,k in enumerate((1,3,6)):
        c=count[j:].sum(axis=0)
        assert min(c)>0
        # M[model,component,axis] is the mean vector increment for this axis.
        M=sums[j:].sum(axis=0).transpose(1,2,0)/c
        raw=gram[j:].sum(axis=(0,1))/c.sum()
        fitted=np.einsum('ijk,ljk,k->il',M,M,c)/c.sum()
        yield str(k),int(c.sum()),M,raw,raw-fitted


def estimate(q,l,n,d,s):
    out={}
    for key,count,M,raw,res in moments((q,l,n),d,s):
        assert np.linalg.eigvalsh(res).min()>=-1e-12*raw.trace()
        rms=np.sqrt(np.diag(raw))
        residual=np.sqrt(np.diag(res))
        assert (residual>0).all()
        iso=np.trace(M,axis1=1,axis2=2)/3
        sym=(M+M.transpose(0,2,1))/2
        shear=sym-iso[:,None,None]*np.eye(3)
        def norm(x):
            return np.linalg.norm(x,axis=(1,2))/np.sqrt(3)
        def by_model(x):
            return dict(zip(labels,x.tolist()))
        out[key]=dict(pairs=count,rms=by_model(rms),residual_rms=by_model(residual),
            residual_fraction=by_model(residual/rms),mean_increment=by_model(M),
            isotropic=by_model(iso),shear=by_model(norm(shear)),antisymmetric=by_model(norm(M-sym)),
            trace_q_over_n=iso[0]/iso[2],residual_q_over_n=residual[0]/residual[2],
            residual_q_over_l=residual[0]/residual[1],residual_q_n_cosine=res[0,2]/(residual[0]*residual[2]))
    return out


def test():
    control()
    x=np.indices((32,31,30),dtype=float)
    d=np.full(x.shape[1:],7)
    d[9,10,11]=0
    for s in (1,4,16):
        for key,count,M,raw,res in moments((2*x+4,-x,3*x),d,s):
            np.testing.assert_allclose(M,np.array([2,-1,3])[:,None,None]*s*np.eye(3))
            np.testing.assert_allclose(res,0,atol=1e-11)
        # Axis-dependent quadratic field with a superposed affine gradient.
        y=x**2
        t=estimate(2*y+7*x,-3*y,y,d,s)['6']
        np.testing.assert_allclose([t['residual_q_over_n'],t['residual_q_n_cosine']],[2,1],rtol=1e-12)
        diff=[]
        for j in range(3):
            a=np.moveaxis(y,j+1,1)
            mask=np.moveaxis(d,j,0)
            keep=np.logical_and.reduce([mask[i:i+len(mask)-s]>=6 for i in range(s+1)])
            b=(a[:,s:]-a[:,:-s])[:,keep]
            diff.append(b-b.mean(axis=1,keepdims=True))
        np.testing.assert_allclose(np.sqrt(np.mean((np.hstack(diff)**2).sum(0))),t['residual_rms']['n'])
    return dict(test=True)


assert sys.argv[1] in ('test','triple')
result=test()
if sys.argv[1]=='triple':
    result=run(estimate)
    ref=json.loads(Path('reference.json').read_text())
    assert result['cells']==ref['cells']
    for s,tab in result['increments'].items():
        for k,r in tab.items():
            expected=ref['increments'][s][k]
            assert expected['pairs']==r['pairs']
            for b in labels:
                np.testing.assert_allclose(r['rms'][b],expected['rms_ms2'][b],rtol=1e-10,atol=0)
print(json.dumps(result,indent=2,allow_nan=False))
