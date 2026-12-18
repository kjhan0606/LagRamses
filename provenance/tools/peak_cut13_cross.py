"""Reassign two evolved CDM catalogues to both meshes in a local periodic solve."""
import json
import numpy as np
from scipy.fft import rfftn, irfftn
from peak_particle_phase import read as particles, deposit
from peak_cut13_compare import read, increments, restrict, compare

def field(delta,h):
    n=len(delta)
    k=2*np.pi*np.fft.fftfreq(n)
    lam=4*np.sin(k/2)**2
    denom=lam[:,None,None]+lam[None,:,None]+lam[None,None,:n//2+1]
    denom[0,0,0]=1
    phi=-rfftn(delta)*h**2/denom
    phi[0,0,0]=0
    p=irfftn(phi)
    def g(axis):
        shift=lambda i:np.roll(p,i,axis)
        return (8*(shift(1)-shift(-1))-(shift(2)-shift(-2)))/(12*h)
    return np.stack([g(i) for i in range(3)])

def check():
    n=32
    k=6*np.pi/n
    x=np.indices((n,)*3)[1]
    for h in (1,2):
        f=field(2+np.cos(k*x),h)
        exact=-np.sin(k*x)*h*(8*np.sin(k)-np.sin(2*k))/(24*np.sin(k/2)**2)
        np.testing.assert_allclose(f[1],exact,atol=1e-12)
        np.testing.assert_allclose(f[[0,2]],0,atol=1e-12)

def crop(x,n):
    j=(x.shape[-1]-n)//2
    return x[(...,)+(slice(j,j+n),)*3]

def local(g,h,r):
    delta=crop(g,2*r//h)/h**3-1
    # Taper the outer eight fine cells. The central measurement spans +/-48.
    x=abs((np.arange(len(delta))+.5)*h-r)
    w=.5+.5*np.cos(np.pi*np.clip((x-r+8)/8,0,1))
    f=field(delta*w[:,None,None]*w[None,:,None]*w[None,None,:],h)
    y=crop(f,96//h)
    return restrict(y) if h==1 else y.copy()

def diagnose(v,ref):
    a,b,c,d=v[13,2],v[14,2],v[13,1],v[14,1]
    parts=dict(native=a-d,catalogue_coarse=a-b,mesh_fine_catalogue=b-d,
               mesh_coarse_catalogue=a-c,catalogue_fine=c-d,interaction=a-b-c+d)
    np.testing.assert_allclose(parts['catalogue_coarse']+parts['mesh_fine_catalogue'],
                               a-d,rtol=1e-10,atol=1e-26)
    return {name:dict(rms_ratio=np.linalg.norm(p)/np.linalg.norm(ref),
                      projection=np.vdot(p,ref)/np.vdot(ref,ref),
                      **compare(p,ref)) for name,p in parts.items()}

def run():
    check()
    radii=(60,66)
    f={r:{} for r in radii}
    counts={}
    for lev in (13,14):
        x,m,factor=particles(f'l{lev}',lev)
        counts[lev]=len(x)
        for h in (1,2):
            g=deposit(x,m,h,np.full(3,.5))
            for r in radii:
                f[r][lev,h]=local(g,h,r)*factor
            del g
        del x,m
    actual=crop(read('l',13)-read('l',14),48)
    out={}
    for s in (1,2,4,8):
        ref=increments(actual,s,True)
        for r in radii:
            v={key:increments(val,s,True) for key,val in f[r].items()}
            out[f'{s}_{r}']=diagnose(v,ref)
    return dict(counts=counts,stats=out)
print(json.dumps(run(),indent=2,allow_nan=False))
