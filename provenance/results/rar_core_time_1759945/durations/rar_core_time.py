"""How much of the Paper I endpoint test survives a dark core?
Run in a fresh copy of the archive with Python 3, NumPy and SciPy.
"""
from itertools import product, combinations
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.optimize import brentq
from rar_halo_core import light, curve, ratios, G, H, DM, save

TIME = 3.0856775814913673e16 / (1.e9 * 365.25 * 86400.)  # kpc / (km/s) to Gyr
F1 = np.log(2.)-.5


def dyn(c):
    # Use the full halo mass for the clock before subtracting cosmic baryons.
    # Reducing the mass by the dark fraction would lengthen the clock.
    return 2*np.pi*TIME/(10*H)*np.sqrt((np.log1p(c)-c/(1+c))/(c**3*F1))


def weights(r,sigma):
    x=np.log10(r)
    a=np.stack([x**j for j in range(3)])
    indices=np.array(list(combinations(range(len(x)),4)))
    # Independent construction using the right null vector of each 3 x 4 design.
    v=np.linalg.svd(a.T[indices].transpose(0,2,1))[2][:,-1,:]
    w=np.zeros((len(v),len(r)))
    w[np.arange(len(v))[:,None],indices]=v
    w/= (abs(w)@sigma)[:,None]
    np.testing.assert_allclose(w@a.T,0.,atol=4.e-11)
    np.testing.assert_allclose(abs(w)@sigma,1.,atol=2.e-13)
    return w


def dual(u,r,sigma):
    # min max_i |u_i - P_2(x_i)| / s_i
    x=np.log10(r)
    design=np.column_stack([x**0,x,x**2])
    a=np.column_stack([np.r_[design,-design],-np.tile(sigma,2)])
    sol=linprog([0.,0.,0.,1.], A_ub=a,b_ub=np.r_[u,-u],
                bounds=[(None,None)]*4,method="highs",
                options={"primal_feasibility_tolerance":1.e-10,
                         "dual_feasibility_tolerance":1.e-10})
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.fun


def decode(g):
    r,b,q,v,e,w=(np.array(g[k]) for k in
                 ('r_kpc','baryon_kms2','qumond_kms','speed_kms','sigma_kms','rows'))
    return r,b,q,2*e/(v*np.log(10)),w


def check_saved(rows,groups,cores):
    # Verify every archived profile with scalar halo parameters, a second
    # speed computation, GLS on adjacent differences and an independent
    # Moore-Penrose solve on the bend observations.
    for a in rows:
        g=groups[int(a["index"])]
        r,b,q,s,w=decode(g)
        m,dc,n=(float(a[k]) for k in ("mass","dc","n"))
        c=6.6*(m*.704e-12)**(-.110)*(1+(m*.704/2.e18)**.4)*10**dc
        rv=(G*m/(100*H**2))**(1/3)
        core=cores[g["galaxy"]]
        def f(t):
            return np.log(1+t)-1+1/(1+t)
        x=r*c/rv
        m0=m*f(x)/f(c)
        halo=DM*m0*((1-np.exp(-2*r/core))/(1+np.exp(-2*r/core)))**n
        u=2*np.log10(q/np.sqrt(b+G*halo/r))
        if a["case"]=="equal_endpoints":
            np.testing.assert_allclose(u[-1],u[0],atol=4e-13,rtol=0.)
        cov=np.diag(s**2) if a['covariance']=='diagonal' else np.outer(s,s)*np.exp(-abs(r[:,None]-r))
        def dist(p):
            d=p@u
            return np.sqrt(d@np.linalg.pinv(p@cov@p.T,rcond=1e-12,hermitian=True)@d)
        ds=dist(np.diff(np.eye(len(r)),axis=0))
        dw=dist(w)
        np.testing.assert_allclose([c,u[-1]-u[0],ds,dw,(dw/ds)**2],
              [float(a[k]) for k in ("c","gap","shape","bends","bend_in_shape")],
              rtol=1.e-8,atol=5.e-11)
    if len(rows)<1836:
        raise ValueError("Missing profiles")


def samples(g,core,i):
    r,b,q,s,w=decode(g)
    quad=weights(r,s)
    for anchor,p in g['photometry'].items():
        for m,dc in product(p['mass_msun'],(-.11,0.,.11)):
            dark,rv,c=curve(r,m,dc)
            td=dyn(c)
            np.testing.assert_allclose(td,2*np.pi*TIME*np.sqrt(
                (rv/c)**3/(G*m*F1/(np.log1p(c)-c/(1+c)))),rtol=1e-13)
            n14=np.tanh(.04*14/td)
            def gap(n):
                u=ratios(r,b,q,dark,core,n)
                return u[-1]-u[0]
            def stats(n):
                u=ratios(r,b,q,dark,core,n)
                z=abs(quad@u)
                j=int(np.argmax(z))
                bend=np.max(abs(w@u)/(abs(w)@s))
                return dict(endpoint=gap(n)/(s[0]+s[-1]),quad=z[j],bend=bend,
                            support=' '.join(str(k) for k in np.flatnonzero(quad[j])))
            if not gap(0)>0:
                raise AssertionError("Baseline sign")
            # Check the endpoint root independently.
            tests={'nfw':0.,'age14':n14,'full':1.}
            if gap(1)<0:
                tests['crossing']=brentq(gap,0.,1.,xtol=1e-14)
            for case,n in tests.items():
                row=stats(n)
                if dc==0. and m==p['mass_msun'][1] or i==0:
                    fit=dual(ratios(r,b,q,dark,core,n),r,s)
                    np.testing.assert_allclose(fit,row['quad'],atol=1e-8)
                yield dict(index=i,tracer=g['tracer'],anchor=anchor,mass=m,dc=dc,
                           c=c,core_kpc=core,case=case,exponent=n,t_dyn=td,
                           t_sf=np.arctanh(n)*td/.04 if n<1 else "",
                           delta_dex=gap(n),**row)


def enclosure(g,p,core,age,ncells):
    # Independent intervals in log M, delta log c and a fraction t in
    # [0,1] of the allowed duration (or t=n for the full structural range).
    # c decreases with M and increases with dc. The dynamical time decreases
    # with c, since d log f(c)/d log c < 2. Max n is at low mass, high dc.
    r,b,q,s,_=decode(g)
    w=weights(r,s)
    mass=np.geomspace(p["mass_msun"][0],p["mass_msun"][2],ncells+1)
    offs=np.linspace(-.11,.11,ncells+1)
    dark,rv,c=curve(r,mass[:,None,None],offs[None,:,None])
    if not (np.all(np.diff(dark,axis=0)>0) and np.all(np.diff(dark,axis=1)>0)
            and np.all(np.diff(c,axis=0)<0) and np.all(np.diff(c,axis=1)>0)):
        raise ValueError("Corner order")
    dl,dh=dark[:-1,:-1],dark[1:,1:]
    cl,ch=c[1:,:-1],c[:-1,1:]
    a=np.log(np.tanh(r/core))
    min_gap=max_quad=min_adv=None
    for k in range(ncells):
        tl=k/ncells
        th=(k+1)/ncells
        nl,nh=(np.tanh(.04*age*tl/dyn(cl)),np.tanh(.04*age*th/dyn(ch))) if age else (tl,th)
        # Each u_i grows with n at fixed NFW and falls as NFW mass grows.
        lo=np.log10(q*q/(b+dh*np.exp(a*nl)))-1.e-12
        hi=np.log10(q*q/(b+dl*np.exp(a*nh)))+1.e-12
        if not np.all(lo<hi):
            raise ValueError("Interval order")
        mid=(hi+lo).reshape(-1,len(r))*.5
        rad=(hi-lo).reshape(-1,len(r))*.5
        upper=(abs(mid@w.T)+rad@abs(w).T).max(axis=1)
        gap=((lo[..., -1]-hi[...,0])/(s[-1]+s[0])).ravel()
        local=[gap.min(),upper.max(),(gap-upper).min()]
        if k==0:
            min_gap,max_quad,min_adv=local
        else:
            min_gap,max_quad,min_adv=min(min_gap,local[0]),max(max_quad,local[1]),min(min_adv,local[2])
    return dict(cells=ncells,mode="age14" if age else "free",endpoint_lower=min_gap,
                quad_upper=max_quad,same_cell_margin=min_adv)


def main():
    groups=json.loads(Path("rings.json").read_text())
    with open("cases.csv") as f:
        rows=list(csv.DictReader(f))
    cores={k:1.75*v for k,v in light().items()}
    check_saved(rows,groups,cores)
    print("Independent speed and distance reconstruction",len(rows))
    tests=[]
    boxes=[]
    for i,g in enumerate(groups):
        core=cores[g["galaxy"]]
        tests.extend(samples(g,core,i))
        for anchor,p in g["photometry"].items():
            age=14 if i==0 else None
            last=None
            for h in ((32,64) if i==0 else (16,32)):
                record=enclosure(g,p,core,age,h)
                if last:
                    assert record["endpoint_lower"]>=last["endpoint_lower"]-1.e-12
                    assert record["quad_upper"]<=last["quad_upper"]+1.e-12
                boxes.append(dict(index=i,tracer=g['tracer'],anchor=anchor,**record))
                last=record
    save("durations.csv",tests)
    save("intervals.csv",boxes)
    for tr in ("sparc","cb1989","circular"):
        for kind in ("nfw","age14","full","crossing"):
            z=[v for v in tests if v['tracer']==tr and v['case']==kind]
            if not z: continue
            print(tr,kind,len(z),*(f"{k} {min(v[k] for v in z):.7g} {max(v[k] for v in z):.7g}"
                  for k in ("endpoint","quad","bend")))
            if kind=='crossing':
                print("age range",min(v['t_sf'] for v in z),max(v['t_sf'] for v in z))
        sizes=sorted(set(a['cells'] for a in boxes if a['tracer']==tr))
        for h in sizes:
            z=[a for a in boxes if a['tracer']==tr and a['cells']==h]
            print(tr,h,"min endpoint, max quad, min margin",min(a['endpoint_lower'] for a in z),
                  max(a['quad_upper'] for a in z),min(a['same_cell_margin'] for a in z))


if __name__=='__main__':
    main()
