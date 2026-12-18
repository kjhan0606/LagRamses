"""Apply a local MOND formula before averaging the Newtonian control."""
import json
from pathlib import Path
import numpy as np
from peak_aperture import centres,measure
from peak_cut13_compare import read,restrict

norm=np.linalg.norm
def algebraic(v):
    mag=norm(v,axis=0)
    assert np.isfinite(mag).all()
    y=np.divide(1.2e-10,mag,out=np.zeros_like(mag),where=mag>0)
    return v*(.5+.5*np.sqrt(1+4*y))

test=np.zeros((3,2))
test[0,1]=1.2e-10
np.testing.assert_allclose(algebraic(test),test*(1+np.sqrt(5))/2,atol=0,rtol=1e-14)

def describe(q,v):
    angle=np.degrees(np.arctan2(norm(np.cross(q,v),axis=1),(q*v).sum(axis=1)))
    return dict(relative=norm(q-v)/norm(q),ratio=norm(v)/norm(q),
                median_angle=float(np.median(angle)))

def centre(v):
    return v-v.mean(0)

def data(b):
    d=Path(b)
    meta=json.loads((d/'summary.json').read_text())
    x=np.load(d/'vectors.npz',allow_pickle=False)
    np.testing.assert_array_equal(x['centres'],centres)
    assert meta['outer_pc']==1458
    return meta,x
early=Path('early').is_dir()
qm,q=data('early' if early else 'q')
nm,n=data('early' if early else 'n')
epoch=qm['epoch']
np.testing.assert_allclose(epoch,nm['epoch'],rtol=1e-11,atol=0)
out={}
archive={}
for k in (13,14):
    dx=nm['dx14_pc'][f'n{k}']
    np.testing.assert_allclose(dx,qm['dx14_pc'][f'q{k}'],rtol=1e-9)
    raw=read('n',k,expected_epoch=epoch,step=8 if early else 160,native=True)
    coarse=restrict(raw) if k==14 else raw
    boost=restrict(algebraic(raw)) if k==14 else algebraic(raw)
    other=algebraic(coarse)
    del raw
    for r in (365,729,1000):
        def avg(v):
            return measure(v,r/dx,1458/dx)
        a,b=q[f'q{k}_{r}'],n[f'n{k}_{r}']
        np.testing.assert_allclose(avg(coarse),b,rtol=1e-6,atol=1e-25)
        v=avg(boost)
        archive[f'alg{k}_{r}']=v
        row=out.setdefault(r,{})
        row[k]=dict(q_vs_alg=describe(a,v),centred_q_vs_alg=describe(centre(a),centre(v)),
                    n_vs_alg=describe(b,v),n_vs_q=describe(b,a),
                    restriction_effect=norm(v-avg(other))/norm(a))
    del coarse,boost,other
for r,row in out.items():
    u,v=[archive[f'alg{k}_{r}'] for k in (13,14)]
    row['resolution_change']=norm(u-v)/norm(v)
np.savez_compressed('boost.npz',centres=centres,**archive)
print(json.dumps(dict(epoch=epoch,inner_pc=out),indent=2,allow_nan=False))
