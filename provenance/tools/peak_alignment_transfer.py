"""Ratio of expected centered moments on the actual discrete Fourier lattice."""
import json
from pathlib import Path
import numpy as np
from scipy.fft import rfftn
from qumond_parent_spectra import spline

n=256
f=np.rint(n*np.fft.fftfreq(n)).astype(int)
s=f[:,None,None]**2+f[None,:,None]**2+np.arange(n//2+1)**2
# Count both members of each complex-conjugate pair. Drop all Nyquist planes.
s[n//2,:,:]=0
s[:,n//2,:]=0
s[:,:,n//2]=0
s=s.ravel()
counts=np.where(np.arange(len(s))%(n//2+1)==0,1.,2.)
counts[s==0]=0
assert counts.sum()==(n-1)**3-1
meta=json.loads(Path("music/normalization.json").read_text())
tables=[np.loadtxt("music/"+b+"/transfer_z99.dat") for b in "ql"]
k=2*np.pi*np.sqrt(np.arange(1,s.max()+1))/100
def radial(w):
    return np.bincount(s,weights=w)[1:]

def ratio(w,x,y):
    cross=np.sum(w*x*y)
    sizes=[np.sum(w*t*t) for t in [x,y]]
    return float(cross/np.sqrt(sizes[0]*sizes[1]))

weights={"volume":radial(counts)}
for r in (4,8):
    window=np.zeros((n,n,n))
    a=np.arange(-r,r+1)
    d=np.stack(np.meshgrid(a,a,a,indexing="ij"),axis=-1)
    window[tuple(d[(d*d).sum(-1)<=r*r].T)]=1
    window/=window.sum()
    power=abs(rfftn(window).ravel())**2
    np.testing.assert_allclose([power[0],power.max()],1.,rtol=1e-14,atol=0)
    weights[str(r)]=radial(counts*(1-power))
out={}
for name,column,exponent in [('density',2,meta['nspec']),('velocity',11,meta['nspec']-2)]:
    # The summed vector transfer contributes k²/k⁴. All positive
    # scale-independent normalizations cancel in a normalized correlation.
    x,y=[spline(t,column,k) for t in tables]
    out[name]={}
    for key,weight in weights.items():
        w=weight*k**exponent
        short=w.copy()
        short[:15]=0
        out[name][key]=dict(all=ratio(w,x,y),no_long=ratio(short,x,y),
                            no_long_unsigned=ratio(short,abs(x),abs(y)),
                            long_fraction=[float(np.sum(w[:15]*t[:15]**2)/np.sum(w*t*t)) for t in (x,y)])
print(json.dumps(out,indent=2,allow_nan=False))
