"""Specific gas torque in periodic discrete heat kernels on a uniform mesh."""
import numpy as np
from scipy.fft import rfftn,irfftn
from scipy.special import ive

def torque(d,g,s,sites):
    n=len(d)
    k=-2*s*s*np.sin(np.pi*np.arange(n)/n)**2
    filt=np.exp(k[:,None,None]+k[None,:,None]+k[None,None,:n//2+1])
    idx=tuple(sites.T)
    def moment(x):
        u=irfftn(filt*rfftn(x))
        m=[]
        for i in range(3):
            delta=np.eye(3,dtype=int)[i]
            m.append((u[tuple(((sites+delta)%n).T)]-u[tuple(((sites-delta)%n).T)])*.5*s*s)
        return u[idx],np.stack(m,axis=1)
    den,m=moment(d)
    assert den.min()>0
    cov=[]
    for component in g:
        a,b=moment(d*component)
        cov.append((b-m*(a/den)[:,None])/den[:,None])
    return np.stack([cov[(i+2)%3][:,(i+1)%3]-cov[(i+1)%3][:,(i+2)%3] for i in range(3)],axis=1)

def validate():
    rng=np.random.default_rng(731)
    d=rng.uniform(.9,1.1,(32,)*3)
    phi=rng.normal(size=d.shape)
    g=np.stack([np.roll(phi,1,i)-np.roll(phi,-1,i) for i in range(3)])
    p=np.array([[0,0,0],[4,17,31]])
    for s in (1,2):
        t=torque(d,g,s,p)
        np.testing.assert_allclose(t,torque(d,g+np.arange(3)[:,None,None,None],s,p),atol=2e-14)
        np.testing.assert_allclose(torque(d**0,g,s,p),0,atol=2e-14)
        x=np.indices((57,)*3).reshape(3,-1).T-28
        w=np.prod(ive(abs(x),s*s),axis=1)
        for pt,expected in zip(p,t):
            ix=tuple(((pt+x)%32).T)
            m=w*d[ix]
            y=x-np.average(x,axis=0,weights=m)
            actual=np.average(np.cross(y,g[(slice(None),)+ix].T),axis=0,weights=m)
            np.testing.assert_allclose(actual,expected,atol=1e-13)

