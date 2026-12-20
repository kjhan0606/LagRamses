"""Check force units and signs using a spherical source and a tilted circular ring."""
import sys
import numpy as np
sys.path.insert(0,".")
from native import assign,poisson,phantom,field_at,write,check,unit,frame,A0,G,SI

check()
n = unit(np.array([3.,1.,-2.]))
x = unit(np.cross(n,[1.,0.,0.]))
y = np.cross(n,x)
theta = np.arange(96)*np.pi/48
u = np.cos(theta[:,None])*x+np.sin(theta[:,None])*y
v = 80*np.cross(n,u)
sample = np.column_stack([2*u,np.ones(len(u)),v,np.ones(len(u))])
np.testing.assert_allclose(frame(sample,5.),n,atol=1.e-14)
np.testing.assert_allclose((v*np.cross(n,u)).sum(axis=1),80.,atol=1.e-12)
np.testing.assert_allclose((v*u).sum(axis=1),0.,atol=1.e-12)
mass = 1.e9
rows = []
for N in (128,256):
    dx = 64./N
    rhs = assign([np.array([[0.,0.,0.,mass]])],N,dx)
    phi = poisson(rhs,dx,.25)
    total = phi+poisson(phantom(phi,dx),dx)
    for r in (2.,3.,4.,6.):
        g = G*mass/r**2
        q = .5*g*(1+np.sqrt(1+4*A0/g))
        b,a = [-(field_at(z,dx,u*r)*u).sum(axis=1) for z in (phi,total)]
        assert np.all(b>0) and np.all(a>b)
        rows.append(dict(n=N,R_kpc=r,newton=g*SI,qumond=q*SI,
                    mean_bar=b.mean()*SI,mean_Q=a.mean()*SI,
                    err_bar=b.mean()/g-1,err_Q=a.mean()/q-1))
        if N==256:
            assert abs(b.mean()/g-1)<.03 and abs(a.mean()/q-1)<.04
write("spherical",rows)
print("NATIVE_SOLVER_VERIFIED")
