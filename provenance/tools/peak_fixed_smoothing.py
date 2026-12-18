"""Dependence of interior L14 acceleration increments on a common real-space filter."""
import sys
import json
from pathlib import Path
import h5py
import numpy as np
from scipy.signal import fftconvolve
from peak_common_increment import load_leaves,physical_units,M_PER_KPC


def filter_cube(g,r):
    # g is the 128^3 cube around the target. Keep exactly the same inner
    # 96^3 cell centres for all kernels. No wrapping or zero-padded support.
    if not r:
        return g[:,16:-16,16:-16,16:-16]
    x=np.arange(-r,r+1,dtype=float)**2
    w=np.maximum(0,1-(x[:,None,None]+x[None,:,None]+x[None,None,:])/r**2)**3
    w/=w.sum()
    s=slice(16-r,112+r)
    return np.stack([fftconvolve(v[s,s,s],w,mode='valid') for v in g])


def stats(g,sep):
    total=power=0.
    for axis in (1,2,3):
        u=np.moveaxis(g,axis,1)
        diff=(u[:,sep:]-u[:,:-sep]).reshape(3,-1)
        total+=np.mean(np.sum(diff**2,axis=0))
        diff-=diff.mean(axis=1)[:,None]
        power+=np.mean(np.sum(diff**2,axis=0))
    return dict(rms=np.sqrt(total/3),residual=np.sqrt(power/3),fraction=np.sqrt(power/total))


def test():
    x=np.indices((128,)*3,dtype=float)
    for r in (0,2,4,8,16):
        field=filter_cube(x*2-14,r)
        np.testing.assert_allclose(field,filter_cube(x*2-14,0),rtol=0,atol=1.e-11)
        for s in (1,4,16):
            y=stats(field,s)
            np.testing.assert_allclose([y['rms'],y['residual']],[2*s,0],atol=1e-10)
    return dict(test=True)


def read(b):
    path=Path(b,'output_00001/data_00001.h5')
    f,m,x,a=load_leaves('l' if b=='l' else 'q',path)
    with h5py.File(path) as h:
        def attr(k):
            return np.asarray(h['header'].attrs[k]).item()
        units=physical_units(path,a,attr('boxlen_ini'),attr('h0'),attr('omega_m'))
    sl=tuple(slice(8224-i-64,8224-i+64) for i in x)
    assert m[sl].shape==(128,128,128) and m[sl].all()
    out=f[(slice(None),)+sl].copy()
    assert np.isfinite(out).all()
    return out*(units.box_kpc*M_PER_KPC/units.time_seconds**2)


def run():
    data={b:read(b) for b in 'qln'}
    out={}
    for r in (0,2,4,8,16):
        smooth={b:filter_cube(v,r) for b,v in data.items()}
        tab=out[r]={}
        for s in (1,4,16):
            row=tab[s]={b:stats(v,s) for b,v in smooth.items()}
            row['q_l_residual']=row['q']['residual']/row['l']['residual']
            row['q_n_residual']=row['q']['residual']/row['n']['residual']
            row['l_residual_vs_raw']=row['l']['residual']/out[0][s]['l']['residual']
    return out


assert sys.argv[1] in ('test','triple')
result=test()
if sys.argv[1]=='triple':
    result=run()
print(json.dumps(result,indent=2,allow_nan=False))
