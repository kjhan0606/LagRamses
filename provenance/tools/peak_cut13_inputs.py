"""Check restriction of the compact L14 fields onto their own L13 hierarchy."""
from pathlib import Path
import json
import numpy as np
import struct

def read(level,name):
    path=Path('prior',f'ic{level}','ic_'+name)
    with path.open('rb') as f:
        h=struct.unpack('<i3i9fi',f.read(56))
    assert h[0]==h[-1]==48
    nx,ny,nz=h[1:4]
    dx=h[4]
    o=np.array(h[5:8])/dx
    np.testing.assert_allclose(o,np.round(o),rtol=0,atol=.001)
    np.testing.assert_allclose([dx,*h[8:-1]],[100/.6736/2**level,.01,.0493017,.9506983,67.36,.0493017],rtol=2e-6)
    d=np.memmap(path,'<f4',offset=56,mode='r',shape=(nz,nx*ny+2))
    assert path.stat().st_size==d.nbytes+56
    assert (d[:,[0,-1]].view('<i4')==nx*ny*4).all()
    return d[:,1:-1].reshape(nz,ny,nx),np.rint(o[::-1]).astype(int)


low,o=read(13,'refmap')
high,p=read(14,'refmap')
assert not (p%2).any() and not (np.array(high.shape)%2).any()
start=p//2-o
shape=np.array(high.shape)//2
assert (start>=0).all() and (start+shape<=low.shape).all()
sl=tuple(slice(i,i+j) for i,j in zip(start,shape))
mask=low[sl]==1
assert mask.sum()==(low==1).sum()==3764250
assert (high==1).sum()==8*mask.sum()
report={}
for name in ('refmap','pvar_00014','deltab','velbx','velby','velbz'):
    a,u=read(13,name)
    b,v=read(14,name)
    assert np.array_equal(u,o) and np.array_equal(v,p)
    assert a.shape==low.shape and b.shape==high.shape
    x=a[sl][mask].astype(float)
    y=np.zeros_like(x)
    for shift in np.ndindex(2,2,2):
        z=b[tuple(slice(k,None,2) for k in shift)][mask]
        if name in ('refmap','pvar_00014'):
            assert np.all(z==1) and np.all(x==1)
        y+=z/8.
    assert np.isfinite(x).all() and np.isfinite(y).all()
    report[name]=dict(relative_l2=np.linalg.norm(x-y)/np.linalg.norm(y),max_abs=np.max(abs(x-y)),
                      mean_low=x.mean(),mean_restricted=y.mean())
for level in (13,14):
    tag,_=read(level,'pvar_00013')
    assert (tag==level/128).all()
print(json.dumps(report,indent=2,allow_nan=False))
