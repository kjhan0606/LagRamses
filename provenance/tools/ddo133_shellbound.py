"""Chebyshev bounds for a spherical extra mass with no parametric density law."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from ddo133_joint import R,RADII,M_PER_KPC,selection,GROUPS,label
from ddo133_mass import TASKS,CASES,MESHES,NATIVE,write_csv

def envelope(x,lo,declining):
    # x = r^3. The slope of G M(<r) against x is proportional to shell density.
    y=np.maximum.accumulate(np.r_[0.,lo])
    if not declining:
        return y[1:]
    knots=[]
    for i in range(len(x)):
        while len(knots)>=2:
            a,b=knots[-2:]
            if (y[b]-y[a])*(x[i]-x[b]) >= (y[i]-y[b])*(x[b]-x[a]):
                break
            knots.pop()
        knots.append(i)
    return np.interp(x[1:],x[knots],y[knots])

def solve(r,b,v,declining,crosscheck=False):
    x=np.r_[0.,r**3]
    def limits(e):
        return r*(np.maximum(0.,v-e)**2-b),r*((v+e)**2-b)
    def test(e):
        lo,hi=limits(e)
        m=envelope(x,lo,declining)
        return (m<=hi+1e-10).all(),m
    low,high=0.,float(v.max()+np.sqrt(abs(b).max()))
    assert test(high)[0]
    if test(0.)[0]:
        high=0.
    else:
        for _ in range(44):
            mid=(low+high)/2
            if test(mid)[0]: high=mid
            else: low=mid
    m=test(high)[1]
    density=np.diff(np.r_[0.,m])/np.diff(x)
    assert density.min()>-1e-8 and (not declining or np.diff(density).max()<1e-8)
    actual=np.sqrt(b+m/r)
    np.testing.assert_allclose(max(abs(actual-v)),high,atol=1e-8,rtol=0)
    if crosscheck:
        # Independent feasibility test in nonnegative shell-density coordinates.
        mat=np.tril(np.ones((len(r),len(r))))*np.diff(x)
        if declining: mat=mat@np.triu(np.ones_like(mat))
        for e in [high+1e-5]+([high-1e-5] if high>1e-5 else []):
            lo,hi=limits(e)
            res=linprog(np.zeros(len(r)),A_ub=np.vstack((mat,-mat)),b_ub=np.r_[hi,-lo],method="highs")
            assert res.status==(0 if e>high else 2),(high,e,res.message)
    return high,actual,density

def inputs(base):
    with open(base/"ddo133_maprar_1754558/products/rar.csv") as f:
        table=list(csv.DictReader(f))
    for k in range(9):
        rows=[r for r in table if int(r["view"])==k]
        np.testing.assert_array_equal(RADII,[float(r["ring"]) for r in rows])
        yield dict(view=k,origin="p3",ml=.3,gas="robust",light="extended",mesh="fine",pa=20+int(rows[0]["dpa"])), *[np.array([float(r[c]) for r in rows]) for c in ("bar","qumond")]
    for i,(ml,j) in enumerate(TASKS):
        origin,pa=CASES[j]
        with np.load(base/f"ddo133_mass_1753409_{i}/products/planes.npz") as z:
            assert z["origin"]==origin and z["ml"]==ml and z["pa"]==pa
            for light in ("extended","cut"):
                for gas in ("robust","natural"):
                    for mesh in MESHES:
                        key=dict(view=-1,origin=origin,ml=ml,gas=gas,light=light,mesh=mesh,pa=pa)
                        yield key,*[z[f"{light}_{gas}_{mesh}_{m}_mean"][1,NATIVE] for m in ("g","q")]

def main(base,out):
    r=np.arange(1.,5.)
    for den in ([3.,2.,1.,0.],[1.,2.,3.,4.]):
        v=np.sqrt(10+np.cumsum(np.diff(np.r_[0.,r**3])*den)/r)
        assert solve(r,0*r+10,v,False,True)[0]==0
        assert (solve(r,0*r+10,v,True,True)[0]==0)==(den[0]==3)
    rows=[]; witness=[]
    for key,g,q in inputs(base):
        for group,args in GROUPS.items():
            ids=np.flatnonzero(R>args[0])
            trip=selection(*args)
            assert np.isin(trip,ids).all()
            a,j,c=np.searchsorted(ids,trip).T
            r=R[ids]
            b=g[ids]*r*M_PER_KPC/1e6
            v=np.sqrt(q[ids]*r*M_PER_KPC/1e6)
            assert np.isfinite(v).all() and v.min()>0
            for dec in (False,True):
                gap,u,d=solve(r,b,v,dec,key["view"]>=0)
                t=np.log(r[j]/r[a])/np.log(r[c]/r[a])
                diff=2*np.log10(v/u)
                delta=diff[j]-(1-t)*diff[a]-t*diff[c]
                meta=dict(**key,group=group,condition="decreasing" if dec else "positive")
                rows.append(dict(**meta,speed=gap,bend=max(abs(delta)),peak=label(trip[np.argmax(abs(delta))])))
                if key["view"]>=0:
                    for ii,p in enumerate(ids):
                        witness.append(dict(**meta,ring=RADII[p],vbar2=b[ii],vq=v[ii],vfit=u[ii],density_proxy=d[ii]))
    assert len(rows)==612
    out.mkdir()
    write_csv(out/"bounds.csv",rows)
    write_csv(out/"witness.csv",witness)
    for group in GROUPS:
        for rule in ("positive","decreasing"):
            for sample in ("views","fine","all"):
                subset=[z for z in rows if z["group"]==group and z["condition"]==rule and
                        (z["view"]>=0 if sample=="views" else z["view"]<0 and (sample=="all" or z["mesh"]=="fine"))]
                x=[z["speed"] for z in subset]
                print(group,rule,sample,len(x),min(x),max(x),sum(v==0 for v in x))
if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
