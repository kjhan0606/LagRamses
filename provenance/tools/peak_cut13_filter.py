"""Common-volume smoothed acceleration comparison at fixed physical resolution."""
from peak_cut13_compare import read,compare,increments,test
from scipy.signal import fftconvolve
import sys
import numpy as np
import json


def smooth(g,r):
    # Both inputs are on the same L13 centres. The central 48^3 cells
    # have all their neighbours within the validated 96^3 parent cube.
    if not r:
        return g[:,24:72,24:72,24:72]
    x=np.arange(-r,r+1,dtype=float)**2
    w=np.maximum(0,1-(x[:,None,None]+x[None,:,None]+x[None,None,:])/r**2)**3
    w/=w.sum()
    s=slice(24-r,72+r)
    return np.stack([fftconvolve(v[s,s,s],w,mode='valid') for v in g])


def check():
    test()
    x=np.indices((96,)*3,dtype=float)
    for r in (0,2,4,8,16):
        y=smooth(x,r)
        np.testing.assert_allclose(y,x[:,24:72,24:72,24:72],atol=1.e-10,rtol=0)
        for sep in (1,2,4,8):
            z=increments(y,sep)
            np.testing.assert_allclose(compare(.95*z,z)['relative_l2'],.05)


def run(b):
    f=[read(b,k) for k in (13,14)]
    out={}
    for r in (0,2,4,8,16):
        g=[smooth(v,r) for v in f]
        table=out[r]={}
        for sep in (1,2,4,8):
            for subtract in (False,True):
                k=str(sep)+('_residual' if subtract else '_full')
                t=compare(*(increments(v,sep,subtract) for v in g))
                t['fine_over_raw']=t['fine_rms']/out[0][k]['fine_rms'] if r else 1.
                table[k]=t
    return out


check()
mode=sys.argv[1]
assert mode in ('check','l','qn')
if mode=='check':
    x=read('l',14)
    result=dict(check=True,shape=x.shape)
else:
    result={b:run(b) for b in mode}
print(json.dumps(result,indent=2,allow_nan=False))
