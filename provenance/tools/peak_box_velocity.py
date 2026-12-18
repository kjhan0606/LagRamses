"""Exact discrete signed velocity moments at fixed bandwidth and pair separation."""
import json
from pathlib import Path
import numpy as np
from scipy.fft import rfft,irfft,next_fast_len
from scipy.integrate import simpson
from qumond_parent_spectra import spline

meta=json.loads(Path('music/normalization.json').read_text())
tf=[np.loadtxt('music/'+b+'/transfer_z99.dat') for b in 'ql']
dx=100/256
separations=(0,4*dx,8*dx)
cut=2*np.pi*112/100
def spectrum(k):
    x,y=[spline(t,11,k)*meta[key] for t,key in
         zip(tf,('velocity_factor_km_s_per_Mpc_h','lcdm_velocity_factor'),strict=True)]
    return np.array([x*x,y*y,x*y])*(meta['force_pnorm']*k**(meta['nspec']-2))

def continuum(n,lo):
    logk=np.linspace(np.log(lo),np.log(cut),n)
    k=np.exp(logk)
    p=spectrum(k)*4*np.pi*k**3
    return np.stack([simpson(p*(2*(1-np.sinc(k*r/np.pi)) if r else 1.),x=logk) for r in separations])

def moments(L):
    # Polynomial coefficient of z^s counts all triples with squared norm s.
    # Weight one axis by |exp(i*k_x*r)-1|^2 for a pair along x.
    R=112*L//100
    assert 100*R==112*L
    limit=R*R
    size=next_fast_len(3*limit+1,real=True)
    j=np.arange(R+1)
    c=np.zeros(limit+1)
    c[j*j]=2
    c[0]=1
    base=rfft(c,size)
    square=base**2
    factor=2*np.pi/L
    out=[]
    for r in separations:
        if r:
            t=c.copy()
            t[j*j]*=4*np.sin(.5*factor*j*r)**2
            coef=rfft(t,size)
            del t
        else:
            coef=base
        raw=irfft(coef*square,size)[:limit+1].copy()
        if not r:
            counts=np.rint(raw)
            assert np.max(abs(raw-counts))<1e-6 and counts[1]==6 and counts[0]==1
            raw=counts
        else:
            assert raw.min()>-1e-6
            raw[counts==0]=0
            raw=np.maximum(raw,0)
            np.testing.assert_allclose(raw[1],8*np.sin(.5*factor*r)**2,rtol=2e-6,atol=1e-9)
        if L<=100:
            a=np.arange(-R,R+1)
            s=a[:,None,None]**2+a[None,:,None]**2+a[None,None,:]**2
            w=np.broadcast_to(4*np.sin(.5*factor*r*a[:,None,None])**2,s.shape) if r else None
            direct=np.bincount(s.ravel(),weights=w.ravel() if r else None)[:limit+1]
            np.testing.assert_allclose(raw,direct,rtol=1e-10,atol=1e-9)
        out.append(raw)
    result=np.zeros((len(out),3))
    for first in range(1,limit+1,200000):
        stop=min(limit+1,first+200000)
        k=factor*np.sqrt(np.arange(first,stop))
        result+=np.array([w[first:stop] for w in out])@spectrum(k).T
    return result*factor**3

def metrics(a):
    x,y,xy=a.T
    assert min(x)>0 and min(y)>0 and np.all(x*y>=xy**2)
    return np.array([np.sqrt(x),np.sqrt(y),xy/np.sqrt(x*y)]).T

ref=metrics(continuum(262145,1.1e-5))
coarse=metrics(continuum(131073,1.1e-5))
np.testing.assert_allclose(coarse,ref,rtol=1e-7,atol=1e-10)
low=metrics(continuum(262145,2.2e-5))
rows=[]
for L in (25,50,100,200,400,800,1600,3200):
    m=metrics(moments(L))
    for r,row,target in zip(separations,m,ref,strict=True):
        rows.append(dict(box=L,separation=r,q_kms=row[0],lcdm_kms=row[1],correlation=row[2],
                         q_ratio=row[0]/target[0],lcdm_ratio=row[1]/target[1],delta_r=row[2]-target[2]))
    print('done',L,flush=True)
Path('summary.json').write_text(json.dumps(dict(cut_h_mpc=cut,separations=separations,
    reference_q_l_r=ref.tolist(),quadrature_change=(coarse-ref).tolist(),low_cut_change=(low-ref).tolist(),
    rows=rows),indent=2,allow_nan=False)+'\n')
