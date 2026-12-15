"""Two-height lower bound on the vertical excess from flat ellipsoids.

Data units are kpc and 1e-11 m/s^2. All positions are retrospective.
Rays follow one azimuth and side at both heights. Ring medians separately
test only axisymmetric haloes. No rotation speed or dispersion is opened.
"""
import csv
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, linprog
from scipy.special import elliprd


def load():
    root = Path(__file__).resolve().parents[1]/"results/rar_direction_1760527"
    rays = root/"rays/sampled.npz"
    rings = root/"direction/directions.csv"
    for path, sha in [(rays, "194abc68bf3c4eef7f9accd519c4b4a3e88cc8ebfaa6d7904ad417ba9bf9e69b"),
                      (rings, "fa612d3f47506a720905c09b6e8c3a91174858a8a1cf672f3943992c607f5c9a")]:
        assert hashlib.sha256(path.read_bytes()).hexdigest() == sha
    rows = np.genfromtxt(rings,delimiter=",",names=True).reshape(20,2,64)
    cases = []
    with np.load(rays) as h:
        s = h["s"]
        np.testing.assert_equal(h["z"].ravel(),[.5,1.,-.5,-1.])
        np.testing.assert_allclose(h["phi"],np.arange(64)*2*np.pi/64)
        assert s.shape==(64,) and np.all(np.diff(s)>0) and min(s)>1.
        np.testing.assert_equal(rows["s"],np.broadcast_to(s,rows.shape))
        np.testing.assert_equal(rows["z"],np.broadcast_to(np.array([.5,1.])[:,None],rows.shape))
        np.testing.assert_allclose(np.hypot(rows["R"],rows["z"]),rows["s"],atol=2.e-12)
        for qi,bi in product(("05","07"),repeat=2):
            q,b = h["qumond"+qi][1],h["newtonian"+bi][1]
            assert q.shape==b.shape==(4,64,64)
            a = np.median(.5*(q[:2]+q[2:]),axis=-1)-np.median(.5*(b[:2]+b[2:]),axis=-1)
            mask = ((rows["box"]==64)&(rows["cell_pc"]==125)&
                    (rows["q_ml"]==int(qi)/10)&(rows["bar_ml"]==int(bi)/10))
            np.testing.assert_allclose(a,rows["Y"][mask].reshape(2,64),atol=5e-12,rtol=0.)
            for side in range(2):
                for i in range(64):
                    cases.append((f"ray_{qi}_{bi}_{side}_{i}",(q-b)[2*side:2*side+2,:,i]))
    for r in rows:
        fields = ("box","cell_pc","q_ml","bar_ml")
        assert all(np.ptp(r[k])==0 for k in fields)
        cases.append(("median_"+"_".join(str(r[k][0,0]) for k in fields),r["Y"]))
    names = np.array([c[0] for c in cases])
    y = np.array([c[1] for c in cases])
    assert len(set(names))==len(cases)==532
    assert y.shape==(532,2,64) and np.all(np.isfinite(y))
    return s, names, y


def ellipsoid(a,b,c,phi,r,z,check=False):
    # Return Y/z divided by 2 pi G rho. The third principal axis is vertical.
    axes = np.square([a,b,c])
    x2 = np.square([r*np.cos(phi),r*np.sin(phi),z])
    def excess(t):
        return np.sum(x2/(axes+t))-1.
    lam = 0. if excess(0.)<=0. else brentq(excess,0.,sum(x2)+1.,xtol=1e-14)
    v = (2./3.)*elliprd(*(axes+lam))
    if check:
        def integrand(t):
            return 1/((axes[2]+t)*np.sqrt(np.prod(axes+t)))
        num = quad(integrand,lam,np.inf,epsabs=2e-14,epsrel=1e-11)[0]
        np.testing.assert_allclose(num,v,rtol=2e-9,atol=0.)
    return lam,a*b*c*v


def validate():
    rng = np.random.default_rng(240317)
    counts = np.zeros(3,dtype=int)
    reverse = 0
    for i in range(540):
        a,b = np.exp(rng.uniform(-1.,2.5,2))
        c = max(a,b)*np.exp(rng.uniform(-2.5,1.))
        phi = rng.uniform(0,2*np.pi)
        R = rng.uniform(.1,9.)
        lo,hi = sorted(rng.uniform(.08,1.6,2))
        q = min(c/max(a,b),1.)
        rp = np.sqrt(R*R+(hi*hi-lo*lo)/q**2 * (1.+(i%2)*rng.uniform(0.,2.)))
        p,u = ellipsoid(a,b,c,phi,rp,lo,i%9==0)
        w,v = ellipsoid(a,b,c,phi,R,hi,i%9==0)
        assert p+5e-11>=w and u<=v*(1.+1e-10)
        counts[0 if p==0. else 1 if w==0. else 2]+=1
        if i%9==0:
            _,sphere = ellipsoid(a,a,a,phi,R,hi)
            np.testing.assert_allclose(sphere,2/3*min(1.,(a/np.hypot(R,hi))**3),rtol=1e-10)
        # The geometric threshold is sharp for a universal ordering.
        # Pick an oblate body containing P but not Q just below the cutoff.
        qc = np.sqrt((hi**2-lo**2)/(rp**2-R**2))
        qthin = .85*qc
        m = np.sqrt(.5*(rp**2+R**2+(hi**2+lo**2)/qthin**2))
        p,u = ellipsoid(m,m,m*qthin,phi,rp,lo)
        w,v = ellipsoid(m,m,m*qthin,phi,R,hi)
        if p==0 and w>0 and u>v:
            reverse+=1
    assert min(counts)>0 and reverse==540
    print("Confocal checks, both interior, mixed, both exterior",counts,"strict reversals below threshold",reverse)
    # A finite Kuzmin pair in units of b, with a lower bound independent of GM/a0.
    def F(t,A):
        return 1./(np.sqrt(t)*(.5+np.sqrt(.25+t/A)))
    tP, tQ = 22**2+1.5**2,20**2+2**2
    floor = 1.-(2./3.)*(tP/tQ)
    ratio = np.sqrt(.75/(22**2-20**2))
    frac = 1.-(2./3.)*F(tQ,np.logspace(-12,12,81))/F(tP,np.logspace(-12,12,81))
    assert np.min(frac)>floor>0. and ratio<.1
    print("Kuzmin P=(22,0.5) Q=(20,1) q* fraction",ratio,floor)


def check_lp(yp,yq):
    # Independently minimize the maximum error in two vertical accelerations.
    A = [[1,0,-1],[-1,0,-1],[0,1,-1],[0,-1,-1],[1,-.5,0]]
    res = linprog([0,0,1],A_ub=A,b_ub=[yp,-yp,yq,-yq,0.],bounds=(0.,None))
    assert res.success
    np.testing.assert_allclose(res.fun,max(0.,(yp-.5*yq)/1.5),atol=1e-8)


def main():
    if not __debug__:
        raise ValueError("Checks require assertions")
    validate()
    s,names,y = load()
    # P is lower and farther out. Q is higher and closer to the centre.
    # Sampled spherical radii are never substituted for cylindrical radii.
    rp,rq = np.sqrt(s*s-.25),np.sqrt(s*s-1.)
    i,j = np.tril_indices(len(s),-1)
    crit = np.sqrt(.75/(rp[i]**2-rq[j]**2))
    assert np.all(crit<1.)
    P,Q = y[:,0,i],y[:,1,j]
    good = np.all((P>0.) & (Q>0.),axis=0)
    print("Positive pairs and total",sum(good),len(crit))
    i,j,crit,P,Q = i[good],j[good],crit[good],P[:,good],Q[:,good]
    margin = P-.5*Q
    frac = margin/P
    def record(k):
        d = dict(sP=s[i[k]],sQ=s[j[k]],RP=rp[i[k]],RQ=rq[j[k]],qstar=crit[k])
        for tag,sl in [("all",slice(None)),("ray",slice(0,512)),("median",slice(512,None))]:
            d[tag+"_gap"] = min(margin[sl,k])
            d[tag+"_error"] = max(0.,d[tag+"_gap"]/1.5)
            d[tag+"_fraction"] = max(0.,min(frac[sl,k]))
        d["tight_gap"] = names[np.argmin(margin[:,k])]
        d["tight_fraction"] = names[np.argmin(frac[:,k])]
        return d
    data = [record(k) for k in range(len(i))]
    def save(file,rows):
        with Path(file).open("x") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    save("pairs.csv",data)
    sel = {}
    low = np.min(margin,axis=0)
    sf = np.min(frac,axis=0)
    sel["minimum_qstar"] = int(np.argmin(np.where(low>0.,crit,np.inf)))
    for q0 in (.1,.12,.15,.2,.3,.4,.6,1.):
        mask = crit<=q0
        if not np.any(mask):
            continue
        for name,values in [("error",low),("fraction",sf)]:
            k = int(np.argmax(np.where(mask,values,-np.inf)))
            sel[f"{name}_{q0}"] = k
    for a,b in [(8.45,7.45),(8.45,7.95),(9.94,8.45),(12.42,8.45)]:
        idx = np.flatnonzero((s[i]==a)&(s[j]==b))
        if len(idx):
            sel[f"fixed_{a}_{b}"] = int(idx[0])
    rows = []
    for k in sorted(set(sel.values())):
        for l in np.unique([0,511,512,531,np.argmin(margin[:,k]),np.argmin(frac[:,k])]):
            check_lp(P[l,k],Q[l,k])
        rows.extend(dict(sP=s[i[k]],sQ=s[j[k]],case=name,YP=p,YQ=q,
                         gap=p-.5*q,fraction=max(0.,1.-.5*q/p)) for name,p,q in zip(names,P[:,k],Q[:,k]))
    save("selected.csv",rows)
    summary = {key:data[k] for key,k in sel.items()}
    for key,row in summary.items():
        print(key,*[f"{row[t]:.7g}" for t in ("sP","sQ","RP","RQ","qstar","all_error","all_fraction")])
    Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
