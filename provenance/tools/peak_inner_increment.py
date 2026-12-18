"""Compare increments on nested base-cell selections, with the gas density fixed."""
import json
from pathlib import Path
import numpy as np


def compare(l,q):
    def norm(f):
        return np.linalg.norm(f)/np.sqrt(f.shape[1])
    assert l.shape==q.shape and np.isfinite(l).all() and np.isfinite(q).all()
    assert norm(l)>0 and norm(q)>0
    s=max(0.,np.vdot(l,q)/np.vdot(l,l))
    c=np.vdot(l,q)/np.linalg.norm(l)/np.linalg.norm(q)
    e=norm(q-s*l)/norm(q)
    np.testing.assert_allclose(e**2,1-max(c,0.)**2,atol=1e-13)
    return dict(lcdm=norm(l),qumond=norm(q),ratio=norm(q)/norm(l),
                cosine=c,scale=s,residual=e)


def report_fields(centre,gl,gq,unit,mode,ref,gas=None):
    if gas is not None:
        from peak_gas_projection import control,split
        control()
        previous=json.loads(Path('previous.json').read_text())
    n=gl.shape[1]
    ijk=np.indices((9,)*3).reshape(3,-1)-4
    d2=np.sum(ijk**2,axis=0)
    tab={}
    for k in (1,2,3,4,16):
        off=ijk[:,d2<=k]
        assert np.array_equal(off,-off[:,::-1])
        ix=(slice(None),)+tuple((centre[:,None]+off)%n)
        def local(f):
            y=f[ix]*unit
            return y-y.mean(axis=1,keepdims=True)
        l,q=local(gl),local(gq)
        a=compare(l,q)
        # Odd component, one member per diametrically opposite pair.
        def odd(x):
            return ((x-x[:,::-1])/2)[:,:off.shape[1]//2]
        b=compare(odd(l),odd(q))
        if k in (4,16):
            aperture_ref=ref[int(np.sqrt(k))]
            for key,value in a.items():
                np.testing.assert_allclose(value,aperture_ref[key],rtol=1e-11,atol=0)
        item=dict(cells=off.shape[1],mean_removed=a,opposite_pairs=b)
        if mode=='zoom':
            coverage=json.loads(Path('coverage.json').read_text())['squared_radius'][str(k)]
            assert coverage['cells']==item['cells']
            item['coarse_cic_fraction']=coverage['cumulative_coarse_cic_fraction']
        if gas is not None:
            assert item==previous[str(k)]
            g=local(gas)
            item['gas_split']=dict(mean_removed=split(g,l,q,a),
                                   opposite_pairs=split(odd(g),odd(l),odd(q),b))
        tab[k]=item
    Path('inner.json').write_text(json.dumps(tab,indent=2,allow_nan=False)+'\n')
