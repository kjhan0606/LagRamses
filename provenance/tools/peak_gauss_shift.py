"""Subtract or add the local coherent acceleration inside the QUMOND flux."""
from pathlib import Path
import json
import runpy
import numpy as np
from scipy.fft import rfftn,irfftn
from scipy.stats import ncx2

s=runpy.run_path(str(Path(__file__).with_name('peak_gauss_total.py')))
n,unit,rhs,gn,extra=(s[k] for k in ('n','unit','rhs','gn','extra'))
with np.load('pairs.npz',allow_pickle=False) as f:
    xyz=f['xyz']
    pairs=f['pairs8_0.01']
    gas=f['gas']
    amp=f['env8']
    p=pairs[np.random.default_rng(20261220).choice(len(pairs),min(256,len(pairs)),replace=False)]
selected=p.ravel()
ix=tuple(xyz[selected].T)
k=2*np.pi*np.fft.fftfreq(n)
window=np.exp(-32*(k[:,None,None]**2+k[None,:,None]**2+k[None,None,:n//2+1]**2))
bulk=np.column_stack([irfftn(rfftn(v)*window)[ix] for v in gn])
np.testing.assert_allclose(np.linalg.norm(bulk,axis=1)*unit,amp[selected],rtol=1e-10,atol=0)
e=-4*n**2*np.sin(np.pi*np.arange(n)/n)**2
lap=e[:,None,None]+e[None,:,None]+e[None,None,:n//2+1]
lap[0,0,0]=1
spec=rfftn(rhs)/lap
spec[0,0,0]=0
phi=irfftn(spec)
# One guard cell on each face for divergence. The largest aperture is
# 4+10*1.5 cells. The field estimate itself uses the full periodic box.
off=np.indices((41,)*3)-20
d2=(off[:,1:-1,1:-1,1:-1]**2).sum(0)
r=np.array([2.,4.])
kernel=ncx2.cdf((r[:,None]/1.5)**2,3,np.arange(d2.max()+1)/1.5**2)
def monopole(src):
    m=np.bincount(d2.ravel(),weights=src[1:-1,1:-1,1:-1].ravel())
    return (kernel@m)*unit/(4*np.pi*n*r**2)
def flux_response(pos,b):
    idx=tuple((pos[:,None,None,None]+off)%n)
    u=phi[idx]
    g=np.stack([v[idx] for v in gn])
    base=rhs[idx]
    source=np.zeros((3,)+u.shape)
    for i in range(3):
        normal=(u-np.roll(u,-1,i))*n
        face=[normal if i==j else .5*(v+np.roll(v,-1,i)) for j,v in enumerate(g)]
        for a,mult in enumerate((0,-1,1)):
            mag=np.sqrt(sum((v+mult*be)**2 for v,be in zip(face,b)))
            ratio=np.divide(1.2e-10/unit,mag,out=np.zeros_like(mag),where=mag>0)
            flux=-(normal+mult*b[i])*2*ratio/(1+np.sqrt(1+4*ratio))
            source[a]+=(flux-np.roll(flux,1,i))*n
    np.testing.assert_allclose(source[0,1:-1,1:-1,1:-1],extra[idx][1:-1,1:-1,1:-1],atol=1e-10,rtol=1e-10)
    return np.stack([monopole(x) for x in (base,*(source+base))])
values=np.stack([flux_response(xyz[i],b) for i,b in zip(selected,bulk)])
np.testing.assert_allclose(values[:,0],gas[selected],rtol=1e-9,atol=1e-24)
assert np.isfinite(values).all()
np.savez_compressed('shift.npz',selected=selected,bulk_ms2=bulk*unit,values=values)
# Pair order is high,low. Measure the enhancement over pure gas, keeping
# the same objects for every field setting, even if a sign changes.
boost=(values[:,1:]/values[:,:1]).reshape(len(p),2,3,2)
report=dict(n=len(p),nonpositive=int((boost<=0).sum()))
for i,key in enumerate(('base','minus','plus')):
    a,b=boost[:,0,i],boost[:,1,i]
    report[key]=dict(high=np.median(a,0).tolist(),low=np.median(b,0).tolist(),
                     paired_delta=np.median(a-b,0).tolist(),high_smaller=np.mean(a<b,0).tolist())
Path('response.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
