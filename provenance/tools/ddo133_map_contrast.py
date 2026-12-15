"""Sensitivity of the required annular quadrupole to all archived baryon fields."""
from pathlib import Path
import sys
import numpy as np
from ddo133_mass import CASES,TASKS,LIGHTS,GASES,MESHES
from ddo133_phase import sample
from ddo133_contrast_bound import bracket,A,KPC,basis,solve,read,write_csv
from ddo133_free_contrast import support

R=A*KPC


def measure(planes,key,pitch,tol=.1,R=R,angles=A):
    assert len(R)==len(angles) and np.all(np.diff(R)>0)
    np.testing.assert_allclose(R/angles,R[0]/angles[0],rtol=1e-12,atol=0)
    (g,N),(q,F)=[sample(planes[key+m+"_plane"],R,pitch) for m in ("g","q")]
    assert np.isfinite([g,q]).all() and min(q)>0
    e,_,den=solve(R,g*R,np.sqrt(q*R),False)
    b=(F[2]-N[2]).ravel()
    scale=np.linalg.norm(b)
    b=b/scale
    row=dict(mean_error=e,target_norm=scale,status="mean_infeasible",lower="",upper="",gap="",core="",tail="")
    if e>0 or min(den)<=0:
        return row,None
    core=.12*den[0]*R[0]**5*np.r_[-3/R**4,2j/R**4]
    tail=.225*den[-1]*np.r_[2*R,2j*R]
    M=basis(R,den,len(R)-1).reshape(len(b),len(R)-1)/scale
    T=np.column_stack((core,tail))/scale
    Q,_=np.linalg.qr(T)
    project=lambda z:z-Q@(Q.conj().T@z)
    result,_,w=bracket(project(M),project(b),tol)
    w=project(w)
    w/=np.linalg.norm(w)
    np.testing.assert_allclose(T.conj().T@w,0,atol=1e-12)
    low=(np.vdot(w,b).real-tol)/support(M,w,64,angles)
    if result is None:
        row.update(status="excluded" if low>1 else "undecided",lower=low)
        return row,w
    l,hi,c=result
    tides=np.linalg.lstsq(T,b-M@c,rcond=None)[0]
    gap=np.linalg.norm(b-M@c-T@tides)
    assert gap<=tol+1e-10 and low<=l+1e-10 and max(abs(c))<=hi+1e-12
    row.update(status="fit",lower=low,upper=hi,gap=gap,core=abs(tides[0]),tail=abs(tides[1]))
    return row,np.r_[w,c,tides]


def main(base,out):
    rows=[]
    cert={}
    ref,=[r for r in read(base/"ddo133_free_contrast_1755298/products/contrast.csv")
          if r["view"]=="0" and float(r["tol"])==.1]
    for task,(ml,i) in enumerate(TASKS):
        origin,pa=CASES[i]
        with np.load(base/f"ddo133_mass_1753409_{task}/products/planes.npz") as data:
            assert data["origin"]==origin and data["pa"]==pa and data["ml"]==ml
            for light in LIGHTS:
                for gas in GASES:
                    for mesh,(box,n) in MESHES.items():
                        key=f"{light}_{gas}_{mesh}_"
                        result,vec=measure(data,key,box/n)
                        if task==5 and key=="extended_robust_fine_":
                            for a,b in (("lower","continuous_lower"),("upper","upper")):
                                np.testing.assert_allclose(result[a],float(ref[b]),atol=1e-8,rtol=0)
                        if vec is not None:
                            cert[f"t{task}_{key}witness"]=vec
                        rows.append(dict(task=task,ml=ml,origin=origin,pa=pa,light=light,gas=gas,mesh=mesh,**result))
        print(task,flush=True)
    assert len(rows)==144
    out.mkdir()
    write_csv(out/"bounds.csv",rows)
    np.savez_compressed(out/"witness.npz",**cert)
    summaries=[]
    for mesh in MESHES:
        block=[r for r in rows if r["mesh"]==mesh]
        for field in ("ml","origin","pa","light","gas"):
            for value in sorted(set(r[field] for r in block)):
                sub=[r for r in block if r[field]==value]
                good=[r for r in sub if r["status"]=="fit"]
                summaries.append(dict(mesh=mesh,field=field,value=value,total=len(sub),fits=len(good),
                    lower=min((r["lower"] for r in good),default=""),
                    upper=max((r["upper"] for r in good),default=""),
                    max_width=max((r["upper"]-r["lower"] for r in good),default=""),
                    max_tide=max((max(r["core"],r["tail"]) for r in good),default="")))
    write_csv(out/"summary.csv",summaries)
    pairs=[]
    for name,levels in (("mesh",("base","fine")),("mesh",("base","wide")),("ml",(.3,.7)),
                        ("light",LIGHTS),("gas",GASES),("origin",("p3","iorio")),("pa",(0,20))):
        def indexed(level):
            return {tuple(r[k] for k in ("ml","origin","pa","light","gas","mesh") if k!=name):r
                    for r in rows if r[name]==level and (name=="mesh" or r["mesh"]=="fine")}
        left,right=map(indexed,levels)
        assert left.keys()==right.keys() and len(left)==(48 if name=="mesh" else 16 if name=="ml" else 24)
        match=[(left[k],right[k]) for k in left if left[k]["status"]==right[k]["status"]=="fit"]
        lower=np.array([b["lower"]-a["upper"] for a,b in match])
        upper=np.array([b["upper"]-a["lower"] for a,b in match])
        pairs.append(dict(field=name,start=levels[0],end=levels[1],n=len(match),up=sum(lower>0),down=sum(upper<0),
                          min_change=min(lower),max_change=max(upper),median_lo=np.median(lower),median_hi=np.median(upper)))
    write_csv(out/"pairs.csv",pairs)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
