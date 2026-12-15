"""Halo profile sensitivity of the archived Paper I ring contrasts.

Read, Agertz & Collins 2016, MNRAS 459, 2573, section 3.3.
The exponent is a structural sensitivity parameter, never fitted to velocities.
Run with NumPy in an empty directory containing rings.json, distances.json
and the two SPARC data rows in photometry.txt. No raw cubes are needed.
"""
from pathlib import Path
import hashlib
import json
import csv
import numpy as np

G = 4.30091727003628e-6
H = .0704
DM = 1-.046/.272
IDENTITY = {"NGC7793": (3.61, 2.19), "DDO154": (4.04, .65)}
BASE = {"rings.json": "243a46e3420fe8e10722bfd2804176db4c7041d9af06d330228796ab42a5b277",
        "distances.json": "16c898ee82ee491eba1f0965546cc298e657eff060963d4f7f210e3d8a25c543"}


def light():
    # Lelli et al. 2016, SPARC_Lelli2016c.mrt. Whitespace tokens for
    # name, distance and 3.6 micron effective radius.
    lines = [x.split() for x in Path("photometry.txt").read_text().splitlines()]
    source = {x[0]: (float(x[1]), float(x[2])) for x in lines}
    if len(lines) != 2 or source != IDENTITY:
        raise ValueError("Incorrect photometry or distance")
    return {name: data[1] for name, data in source.items()}


def curve(r, mass, dc):
    rv = np.cbrt(G*mass/(100*H**2))
    z = mass*.704/1.e12
    c = 6.6*z**(-.11)*(1+(z/2.e6)**.4)*10**dc
    def f(x):
        return np.log1p(x) - x/(1+x)
    if np.any(r<=0) or np.any(r>=rv):
        raise ValueError("Radius outside halo")
    return G*DM*mass*f(r*c/rv)/(r*f(c)), rv, c


def ratios(r, b, q, dark, core, n):
    # b and dark are squared speeds, q is a speed.
    if not 0 <= n <= 1 or core <= 0:
        raise ValueError("Invalid core")
    return np.log10(q*q/(b+dark*np.tanh(r/core)**n))


def operators(r, w, sigma, exponential):
    """Whiten via Cholesky, then form orthonormal shape and bend coordinates."""
    corr = np.exp(-abs(r[:,None]-r)) if exponential else np.eye(r.size)
    cov = np.outer(sigma,sigma)*corr
    chol = np.linalg.cholesky(cov)
    x = np.log10(r)
    x = (x-x.mean())/np.ptp(x)
    design = np.column_stack((x**0,x,x*x))
    np.testing.assert_allclose(w@design,0.,atol=2.e-13)
    q, _ = np.linalg.qr(np.linalg.solve(chol,design),mode="complete")
    modes = np.linalg.solve(chol.T,q).T
    _, s, vt = np.linalg.svd(w@chol,full_matrices=False)
    rank = np.count_nonzero(s>1.e-10*s[0])
    if rank != {7:2,12:5}[r.size]:
        raise ValueError("Wrong rank")
    bend = np.linalg.solve(chol.T,vt[:rank].T).T
    np.testing.assert_allclose(bend@cov@bend.T,np.eye(rank),atol=2.e-12)
    return modes, bend, cov


def distances(u, op):
    modes, bend, _ = op
    coeff = modes@u
    shape = float(np.linalg.norm(coeff[1:]))
    resid = float(np.linalg.norm(coeff[3:]))
    dw = float(np.linalg.norm(bend@u))
    if not (0 < shape and 0 <= dw <= resid+1e-10 and resid <= shape+1e-10):
        raise AssertionError("Distance hierarchy")
    return dict(shape=shape, bends=dw, residual=resid,
                slope_in_shape=float((coeff[1]/shape)**2), bend_in_shape=(dw/shape)**2)


def endpoint_root(fun):
    """Find an interior example of equal endpoint ratios when the signs differ."""
    def gap(n):
        u=fun(n)
        return u[-1]-u[0]
    a,b = 0.,1.
    y = gap(a)
    if y*gap(b) >= 0:
        return None
    for _ in range(54):
        m=(a+b)/2
        if y*gap(m)>0:
            a=m
        else:
            b=m
    if abs(gap(m))>2.e-14:
        raise ArithmeticError("Endpoint mismatch")
    return m


def bounds(r,b,q,core,masses,n,size=128):
    """Interval enclosures of signed endpoint gap over all mass/concentration cells."""
    # d log c/d log M in [-0.11,0], 0 < d log f(x)/d log x < 2
    # and the latter decreases with x. Thus dark squared speed grows
    # with either halo variable, as does the cored term at fixed n.
    m=np.geomspace(masses[0],masses[-1],size+1)[:,None,None]
    dc=np.linspace(-.11,.11,size+1)[None,:,None]
    sl=slice(None,None,len(r)-1)
    dark,rv,c=curve(r[sl],m,dc)
    if not (np.all(np.diff(c,axis=0)<0) and np.all(np.diff(dark,axis=1)>0)
            and np.all(np.diff(dark,axis=0)>0)):
        raise ValueError("Invalid halo domain")
    u=ratios(r[sl],b[sl],q[sl],dark,core,n)
    lo,hi=u[1:,1:],u[:-1,:-1]
    l=float((lo[...,1]-hi[...,0]).min()-1.e-12)
    h=float((hi[...,1]-lo[...,0]).max()+1.e-12)
    d=u[...,1]-u[...,0]
    if not l<=d.min()<=d.max()<=h:
        raise AssertionError("Grid escapes envelope")
    return dict(n=n,lower=l,upper=h,grid_min=float(d.min()),grid_max=float(d.max()))


def save(path, records):
    with open(path, "x") as f:
        out=csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(records)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    for name,digest in BASE.items():
        if hashlib.sha256(Path(name).read_bytes()).hexdigest()!=digest:
            raise ValueError(name)
    re=light()
    groups=json.loads(Path("rings.json").read_text())
    old=json.loads(Path("distances.json").read_text())
    rows, ranges=[],[]
    count=0
    for ix,g in enumerate(groups):
        r,b,q,w,v,err=(np.array(g[k]) for k in
                       ("r_kpc","baryon_kms2","qumond_kms","rows","speed_kms","sigma_kms"))
        core=1.75*re[g["galaxy"]]
        sigma=2/np.log(10)*err/v
        ops={label:operators(r,w,sigma,label!="diagonal")
             for label in ("diagonal","exponential_1kpc")}
        for anchor,cal in g["photometry"].items():
            key=dict(index=ix,galaxy=g["galaxy"],tracer=g["tracer"],anchor=anchor,
                     core_kpc=core,inner=r[0],outer=r[-1])
            for n in (0.,.5,1.):
                ranges.append(dict(**key,**bounds(r,b,q,core,cal["mass_msun"],n)))
            for im,m in enumerate(cal["mass_msun"]):
                for dc in (-.11,0.,.11):
                    dark,rv,c=curve(r,m,dc)
                    nom=(im==1 and dc==0.)
                    if nom:
                        np.testing.assert_allclose([rv,c],[cal["nominal_r_kpc"],cal["nominal_c"]],rtol=1.e-12)
                    if np.tanh(rv/core)<1-1.e-14:
                        raise ValueError("Core changes the mass at the overdensity radius")
                    def fun(n):
                        return ratios(r,b,q,dark,core,n)
                    cases={"cusp":0.,"partial":.5,"core":1.}
                    root=endpoint_root(fun)
                    if root is not None:
                        cases["equal_endpoints"]=root
                    for test,n in cases.items():
                        u=fun(n)
                        for label,op in ops.items():
                            vals=distances(u,op)
                            if nom and test=="cusp":
                                matching=[o for o in old if o['anchor']==anchor and o['tracer']==g['tracer']
                                          and o['covariance']==label and all(o[k]==z for k,z in g['setting'].items())]
                                ref,=matching
                                for k,x in vals.items():
                                    np.testing.assert_allclose(x,ref['nominal'][k],rtol=2.e-8,atol=1.e-11)
                                count+=1
                            gap=u[-1]-u[0]
                            rows.append(dict(**key,mass=m,c=c,dc=dc,nominal=int(nom),case=test,n=n,
                                             covariance=label,gap=gap,
                                             endpoint_B=abs(gap)/(sigma[-1]+sigma[0]),**vals))
    assert len(groups)==17 and count==68 and len(ranges)==102
    assert len([z for z in rows if z['case']!='equal_endpoints'])==1836
    save('cases.csv', rows)
    save('bounds.csv', ranges)
    print("Reproduced 68 NFW controls.")
    for tr in ("sparc","cb1989","circular"):
        for test in ("cusp","partial","core","equal_endpoints"):
            z=[a for a in rows if a['tracer']==tr and a['case']==test and a['nominal'] and a['covariance']=='diagonal']
            if z:
                print(tr,test,len(z),*(f"{k} {min(a[k] for a in z):.6g} {max(a[k] for a in z):.6g}"
                      for k in ("n","gap","shape","bends","slope_in_shape","bend_in_shape")))
        for n in (0.,.5,1.):
            z=[a for a in ranges if a['tracer']==tr and a['n']==n]
            print(tr,"envelope",n,min(a["lower"] for a in z),max(a["upper"] for a in z))


if __name__=="__main__":
    main()
