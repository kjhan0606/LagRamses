"""Remove radial information and hide true pressure in the mixed spectral test."""
import numpy as np
import csv

rows=[]
press=("cold","fixed","gradient")
with np.load("trials.npz") as z:
    for tag in ("R","NA"):
        ref=np.stack([z[tag+"_"+p+"_ref"] for p in press])
        obs=np.stack([z[tag+"_"+p+"_obs"] for p in press])
        for j,halo in enumerate(("nfw","dc14","nfw_oval","dc14_oval"),1):
            for m in (3,5):
                for drop in ((),(0,),(1,),(2,),(3,),(4,),(5,),(2,3)):
                    keep=np.delete(np.arange(6),list(drop)) if drop else np.arange(6)
                    x=np.take(ref[:,[0,j],:,3:m+2],keep,axis=2).reshape(3,2,-1)
                    y=np.take(obs[:,[0,j],:,:,3:m+2],keep,axis=3).reshape(3,2,144,-1)
                    for i,p in enumerate(press):
                        d=np.linalg.norm(y[i,:,:,None,None]-x,axis=-1)
                        for rule,select in (("matched",[i]),("omit",[k for k in range(3) if k!=i]),
                                            ("cold_only",[0]),("all",[0,1,2])):
                            dist=d[:,:,select,:].min(axis=2)
                            if np.any(dist[:,:,0]==dist[:,:,1]) or not np.isfinite(dist).all():
                                raise ValueError("Ambiguous trial")
                            ok=dist.argmin(axis=2)==np.arange(2)[:,None]
                            score=ok.mean()
                            rows.append(dict(beam=tag,support=p,max_order=m,halo=halo,library=rule,
                                             omit="_".join(str(110+11*k) for k in drop) or "none",
                                             q=ok[0].mean(),alternative=ok[1].mean(),balanced=score))
with open("scores.csv") as stream:
    baseline={(x["beam"],x["support"],int(x["max_order"]),x["halo"]):float(x["balanced"])
              for x in csv.DictReader(stream)}
check={(r["beam"],r["support"],r["max_order"],r["halo"]):r["balanced"] for r in rows
       if r["library"]=="matched" and r["omit"]=="none"}
if check!=baseline or len(check)!=48 or len(rows)!=1536:
    raise ValueError("Reference mismatch")
for rule in ("matched","omit","cold_only","all"):
    for m in (3,5):
        for n in ("none","single","double"):
            subset=[r for r in rows if r["library"]==rule and r["max_order"]==m
                    and ("none" if r["omit"]=="none" else "double" if "_" in r["omit"] else "single")==n]
            worst=min(subset,key=lambda r:r["balanced"])
            print(rule,m,n,"min",worst["balanced"],worst["beam"],worst["halo"],worst["support"],worst["omit"],
                  "below90",sum(r["balanced"]<.9 for r in subset),len(subset))
with open("holdout.csv","w") as stream:
    wr=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
    wr.writeheader()
    wr.writerows(rows)
