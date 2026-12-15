"""Optimize independent M/L tolerances after imposing a projected angular gap."""
import csv
from pathlib import Path
import sys
import numpy as np
from sparc_cross_pairs import collect,write_csv


def main(path,out):
    windows=collect(path)
    with open("prior.csv") as f:
        prior={(s["mode"],float(s["tolerance"])):int(s["nearby_nonpilot"]) for s in csv.DictReader(f)}
    windows=[s for s in windows if s["near"] and not s["pilot"]]
    g=10**np.stack([s["log"] for s in windows])
    f=np.stack([s["frac"] for s in windows])
    gas=f[:,1]*g[:,1,1]
    np.testing.assert_allclose(f*g[:,:,1],np.broadcast_to(gas[:,None],f.shape),rtol=1e-11,atol=1.e-25)
    centre=g[:,1]
    slope=abs(g[:,2]-g[:,0])/.4
    np.testing.assert_allclose(centre,(g[:,0]+g[:,2])/2,rtol=1e-12,atol=0)
    i,j=np.triu_indices(len(windows),1)
    names=np.array([s["name"] for s in windows])
    mask=(names[i]!=names[j])&(abs(f[i,1]-f[j,1])>=.5)
    i,j=i[mask],j[mask]
    spacing=np.array([s["minor"] for s in windows])
    limit=np.array([max(0.,{"UGC00731":30.,"UGC07524":30.,"KK98-251":10.}.get(s["name"],0.)) for s in windows])
    allowed=spacing>=limit
    def evaluate(width,t):
        def interval(k):
            lo=centre[k]-slope[k]*width[:,None]
            hi=centre[k]+slope[k]*width[:,None]
            a,b=gas[k]/lo[:,1],gas[k]/hi[:,1]
            return lo,hi,np.minimum(a,b),np.maximum(a,b)
        a,b,c,d=interval(i)
        e,h,l,m=interval(j)
        gap=np.log10(np.maximum(h/a,b/e)).max(1)
        diff=np.maximum(c-m,l-d)
        return (gap<=t)&(diff>=.5),gap,diff
    out.mkdir()
    counts=[]
    rank=[]
    for t in (.10,.15,.20):
        lo=np.zeros(len(i))
        hi=np.full(len(i),.2)
        nominal,_,_=evaluate(lo,t)
        full,_,_=evaluate(hi,t)
        for flag,key in ((nominal,"nominal"),(full,"independent")):
            assert len(set(zip(names[i[flag]],names[j[flag]])))==prior[key,t]
        for _ in range(30):
            mid=(lo+hi)/2
            good,_,_=evaluate(mid,t)
            lo=np.where(good,mid,lo)
            hi=np.where(good,hi,mid)
        lo[full]=.2
        ok,gap,df=evaluate(lo,t)
        assert np.array_equal(ok,nominal)
        for cut in (0,5,10,15,20):
            keep=nominal&(spacing[i]>=cut)&(spacing[j]>=cut)
            if cut:
                keep &= allowed[i]&allowed[j]
            selected={}
            for k in np.flatnonzero(keep):
                a,b=windows[i[k]],windows[j[k]]
                score=(-lo[k],-min(a["minor"],b["minor"]),gap[k],k)
                key=a["name"],b["name"]
                if key not in selected or score<selected[key]:
                    selected[key]=score
            ids=[s[-1] for s in sorted(selected.values())]
            counts.append(dict(tol=t,spacing=cut,pairs=len(ids),width05=sum(lo[k]>=.05 for k in ids),
                               width10=sum(lo[k]>=.10 for k in ids),width20=sum(full[k] for k in ids),
                               max_halfwidth=max((lo[k] for k in ids),default="")))
            for k in ids:
                a,b=windows[i[k]],windows[j[k]]
                rank.append(dict(tol=t,spacing=cut,a=a["name"],b=b["name"],ra=a["radii"],rb=b["radii"],
                    halfwidth=lo[k],worst_dex=gap[k],gas_floor=df[k],minor_a=a["minor"],minor_b=b["minor"],
                    used=int(a["used"])+int(b["used"]),fa=f[i[k],1],fb=f[j[k],1]))
    write_csv(out/"counts.csv",counts)
    write_csv(out/"rank.csv",rank)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
