"""Convex fit of four real quadrupole coefficients with per-ring norm limits."""
import numpy as np
from scipy.optimize import minimize,nnls

def constrained(X,d,V,sol,forces):
    # Each input variable represents 100 (km/s)^2.
    A=100*X
    Z=np.concatenate([sol[:,:,:]/(.2*V[:,None,None]),forces/(.1*V[:,None,None]**2)],axis=0)
    Z=np.concatenate([Z.real,Z.imag],axis=1)
    B=100*Z[:,:,1:]
    y=Z[:,:,0]
    G=B.transpose(0,2,1)@B
    g=np.einsum("nki,nk->ni",B,y)
    h=(np.sum(y*y,axis=1)-1)/2
    if h.max()>=0:
        raise ValueError("No strictly feasible baseline")
    H=A.T@A
    b=A.T@d
    def slopes(x):
        return (G@x)+g
    def slack(x):
        return -(.5*(G@x)+g)@x-h
    def obj(x):
        r=A@x-d
        return .5*(r@r)
    res=minimize(obj,np.zeros(4),jac=lambda x:H@x-b,method="SLSQP",
                 constraints=dict(type="ineq",fun=slack,jac=lambda x:-slopes(x)),
                 options=dict(maxiter=200,ftol=1e-12))
    x=res.x
    if not np.isfinite(x).all():
        raise ValueError("Invalid fit")
    # Contract towards the strictly feasible origin if a boundary rounded out.
    if min(slack(x))<0:
        lo,hi=0.,1.
        for _ in range(55):
            t=(lo+hi)/2
            if min(slack(x*t))>=0:
                lo=t
            else:
                hi=t
        x=x*lo
    active=slack(x)<1e-6
    lam=np.zeros(len(h))
    if active.any():
        lam[active]=nnls(slopes(x)[active].T,b-H@x)[0]
    # Nonnegative multipliers give a lower bound by minimizing the Lagrangian.
    Q=H+np.einsum("n,nij->ij",lam,G)
    v=b-lam@g
    lower=np.sqrt(max(0,d@d+2*lam@h-v@np.linalg.solve(Q,v)))
    upper=np.linalg.norm(A@x-d)
    norms=np.linalg.norm(B@x+y,axis=1)
    if not (norms.max()<=1+1e-10 and -1e-8<=upper-lower<1e-4 and upper<=np.linalg.norm(d)+1e-9):
        raise ArithmeticError((res.message,upper,lower,norms.max()))
    return lower,upper,.2*max(norms[:6]),.1*max(norms[6:]),*(100*x)
