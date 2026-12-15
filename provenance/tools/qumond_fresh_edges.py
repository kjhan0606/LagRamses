"""Separate AMR field and cloud averaging effects on a frozen baryonic source."""
import json
import numpy as np
from paired_composite import topology
from qumond_remap_fft import owner, uniform
from qumond_remap_source import solver


def reference(rows,n,coeff,a0,center,width):
    ids=owner(rows,n)
    counts=(rows[:,5]*n)**3
    # The physical cloud is well inside the periodic domain in this test.
    assert np.all((center>width/2)&(center<1-width/2))
    lo=np.arange(n)/n
    w=np.maximum(0,np.minimum(lo+1/n,center[:,None]+width/2)-
                 np.maximum(lo,center[:,None]-width/2))/width
    np.testing.assert_allclose(w.sum(1),1,atol=1e-13,rtol=0)
    q=uniform(rows[ids,6],coeff,a0)[1]
    projected=np.column_stack([-np.bincount(ids.ravel(),weights=f.ravel())/counts for f in q])
    direct=np.array([-np.einsum('ijk,i,j,k->',f,*w,optimize=True) for f in q])
    return projected,direct


def inspect(j):
    file=f'composite_epoch_{j:05d}_leaf.tsv'
    with open(file) as stream:
        coeff,a0,*ext=map(float,next(stream).split()[2:])
        assert not any(ext)
        a=float(next(stream).split()[2])
        clock=next(stream)
        rows=np.loadtxt(stream)
    with open(f'sinks_epoch_{j:05d}.tsv') as stream:
        width=float(next(stream).split()[2])
        assert next(stream)==clock
        body=np.loadtxt(stream)
    assert body.shape==(13,) and len(rows)==1016
    center=body[4:7]
    v=rows[:,5]**3
    half=rows[:,5,None]/2
    x=rows[:,2:5]
    weights=np.maximum(0,np.minimum(x+half,center+width/2)-
                       np.maximum(x-half,center-width/2)).prod(1)/width**3
    np.testing.assert_allclose(weights.sum(),1,atol=1e-13,rtol=0)
    measured=rows[:,10:13]
    sink=weights@measured
    np.testing.assert_allclose(sink,body[10:13],rtol=1e-12,atol=1e-16)
    independent=solver(rows,coeff,a0)(rows[:,6])[0][1]
    norm=np.linalg.norm
    same_mesh=norm(independent-measured)/norm(measured)
    assert same_mesh<1e-6, same_mesh
    left,right,_,_=topology(rows)
    jump=rows[left,1]!=rows[right,1]
    edge=np.zeros(len(rows),bool)
    edge[left[jump]]=edge[right[jump]]=True
    refs=[reference(rows,n,coeff,a0,center,width) for n in (64,128,256)]
    ref,direct=refs[-1]
    projected=weights@ref
    err=v*((ref-measured)**2).sum(1)
    groups={}
    for level in (0,3,4,5):
        levelmask=(rows[:,1]==level) if level else np.ones(len(v),bool)
        for label,mask in [('edge',edge),('interior',~edge),('all',v>0)]:
            sel=levelmask&mask
            if not sel.any():
                continue
            def scaled(diff):
                return norm(diff[sel]*np.sqrt(v[sel,None]))/norm(ref[sel]*np.sqrt(v[sel,None]))
            groups[f'{level}_{label}']=dict(cells=int(sel.sum()),volume=v[sel].sum(),
                cloud=weights[sel].sum(),error_share=err[sel].sum()/err.sum(),
                discrepancy=scaled(measured-ref),shift=scaled(refs[1][0]-ref))
    return dict(a=a,same_mesh=same_mesh,groups=groups,
                amr=sink.tolist(),direct=direct.tolist(),projected=projected.tolist(),
                total=norm(sink-direct)/norm(direct),field=norm(sink-projected)/norm(direct),
                averaging=norm(projected-direct)/norm(direct),
                shifts=[norm(x[1]-y[1])/norm(direct) for x,y in zip(refs,refs[1:])])


if __name__=="__main__":
    print(json.dumps({j:inspect(j) for j in (6,11,16)},allow_nan=False,indent=2))
