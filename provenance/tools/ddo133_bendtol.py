"""Bounds on approximate DDO 133 bend matching at finite speed tolerance."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from ddo133_joint import R,RADII,GROUPS,selection,bends,label,M_PER_KPC,write_csv


def bounds(r,b,q,C,tol,decline,*,dex=False):
    # x is the total force ratio. The halo mass at each sample is
    # proportional to r^2*(q*x-b). Parameterize the halo by nonnegative
    # shell densities or their successive nonnegative decreases.
    v=np.sqrt(q*r)
    if dex:
        lo=np.full_like(v,10**(-tol))
        hi=np.full_like(v,10**tol)
    else:
        lo=(1-tol/v)**2
        hi=(1+tol/v)**2
        assert min(v)>tol
    A=np.tril(np.ones((len(r),len(r))))*np.diff(np.r_[0,r**3])
    if decline:
        A=A@np.triu(np.ones_like(A))
    A=A/(q*r*r)[:,None]
    A/=A.max(0)
    B=b/q
    m=len(r)
    # Variables are density coordinates, log10 force ratios, and peak bend.
    I=np.eye(m)
    Z=I*0
    lhs=[]
    rhs=[]
    def add(X,Y,y):
        lhs.append(np.column_stack((X,Y,np.zeros(m))))
        rhs.append(y)
    add(A,Z,hi-B)
    add(-A,Z,B-lo)
    slope=np.log10(hi/lo)/(hi-lo)
    add(slope[:,None]*A,-I,slope*(lo-B)-np.log10(lo))
    for p in np.linspace(0.,1.,17):
        at=lo+p*(hi-lo)
        slope=1/(at*np.log(10.))
        add(-slope[:,None]*A,I,np.log10(at)+slope*(B-at))
    for sign in (1,-1):
        lhs.append(np.column_stack((np.zeros_like(C),sign*C,-np.ones(len(C)))))
        rhs.append(np.zeros(len(C)))
    M=np.vstack(lhs)
    d=np.concatenate(rhs)
    c=np.eye(2*m+1)[-1]
    res=linprog(c,A_ub=M,b_ub=d,bounds=[(0,None)]*m+[(None,None)]*m+[(0,None)],
                method='highs',options={'primal_feasibility_tolerance':1e-9,
                                        'dual_feasibility_tolerance':1e-9})
    assert res.success,res.message
    # A dual lower bound with any residual covered by finite variable ranges.
    dual=np.minimum(res.ineqlin.marginals,0)
    cost=c-M.T@dual
    # Each column of A is nonnegative with maximum one. A zero halo is
    # not needed to bound the optimum: log ratios alone bound the peak.
    L=np.r_[np.zeros(m),np.log10(lo),0.]
    U=np.r_[np.full(m,max(hi-B)),np.log10(hi),2*max(abs(np.log10(np.r_[lo,hi])))]
    lower=max(0.,d@dual+np.minimum(cost*L,cost*U).sum()-1.e-10)
    x=B+A@np.maximum(0,res.x[:m])
    err=v*(np.sqrt(x)-1)
    assert max(abs(np.log10(x) if dex else err))<=tol+1e-7
    gap=-C@np.log10(x)
    upper=max(abs(gap))
    assert lower<=upper+1.e-9
    return lower,upper,gap,x,err


def main(base,out):
    with (base/'ddo133_bendmesh_1755580/products/profiles.csv').open() as f:
        records=list(csv.DictReader(f))
    use=R>1.
    trip=selection(*GROUPS['broad'])
    C=bends(trip,10**np.eye(len(R))[use]).T
    r=R[use]
    results=[]
    samples=[]
    for n in (256,512,1024):
        rows=[a for a in records if int(a['n'])==n and a['angles']=='1024']
        np.testing.assert_array_equal([float(a['ring']) for a in rows],RADII[use])
        b,q=[np.array([float(a[k]) for a in rows])*M_PER_KPC/1e6 for k in ('bar','qumond')]
        for tol in (.5,1.,2.,4.):
            for dec in (False,True):
                low,high,gap,x,err=bounds(r,b,q,C,tol,dec)
                if not dec:
                    # A direct equality witness must exist for nonnegative shells.
                    assert min(np.diff(np.r_[0,r*r*(q-b)]))>=0 and low<1e-9
                    high=0.
                    x=np.ones_like(x)
                    err=np.zeros_like(x)
                meta=dict(n=n,tol=tol,declining=dec)
                results.append(dict(**meta,lower=low,upper=high,max_speed=max(abs(err)),
                                    peak=label(trip[np.argmax(abs(gap))]) if high else ''))
                for a,ratio,dv in zip(RADII[use],x,err):
                    samples.append(dict(**meta,ring=a,total_over_q=ratio,delta_kms=dv))
    out.mkdir()
    write_csv(out/'bounds.csv',results)
    write_csv(out/'witness.csv',samples)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
