"""Freeze acceptance radii while changing the family of allowed DDO 133 quadrupoles."""
import csv,sys
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
base,out=map(Path,sys.argv[1:])
def read(name):
    with open(base/"ddo133_quadscore_1754708/products"/(name+".csv")) as f:
        return list(csv.DictReader(f))
bounds={(r["tag"],r["metric"],r["library"],int(r["fold"]),int(r["side"])):float(r["radius"]) for r in read("limits")}
prior=read("scores")
X=np.column_stack((np.ones(6),np.log(np.arange(110,166,11)/132)))
rows=[]
with np.load(base/"ddo133_quadnoise_1754679/products/mock.npz") as data:
    for tag in ("NA","R"):
        ref=np.stack([data[f"{tag}_{k}_ref"] for k in (0,9)])
        obs=np.stack([data[f"{tag}_{k}_trials"] for k in (0,9)])
        for metric,P in (("full",np.eye(6)),("local",np.eye(6)-X@np.linalg.pinv(X))):
            d=cdist((P@obs[...,3:5]).reshape(-1,12),(P@ref[...,3:5]).reshape(-1,12)).reshape(2,4,3,144,2,4,12).min(axis=(4,6))
            for calibration in ("sphere","expanded"):
                limit=np.repeat([[bounds[tag,metric,calibration,c,s] for s in (0,1)] for c in range(4)],36,axis=0)
                for lib,ids in (("sphere",[1]),("one_only",[1,2]),("four_only",[1,3]),("expanded",[1,2,3])):
                    dist=np.stack((d[...,0],d[...,ids].min(axis=-1)),axis=-1)
                    ok=dist<=limit
                    for i,source in enumerate(data["names"]):
                        for j,age in enumerate(data["ages"]):
                            for k,centre in enumerate(("p3","iorio")):
                                a,b=ok[k,i,j].T[[int(i>0),int(i==0)]]
                                res=dict(correct=sum(a&~b),wrong=sum(~a&b),both=sum(a&b),neither=sum(~a&~b))
                                assert sum(res.values())==144
                                if lib==calibration:
                                    z,=[r for r in prior if (r["tag"],r["metric"],r["library"],r["centre"],r["source"],int(r["age"]))==(tag,metric,lib,centre,source,age)]
                                    assert all(int(z[s])==v for s,v in res.items())
                                rows.append(dict(tag=tag,metric=metric,calibration=calibration,library=lib,centre=centre,source=source,age=age,**res))
assert len(rows)==768
out.mkdir()
with open(out/"transfer.csv","x",newline="") as f:
    w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
for age in (35,85):
    for src in ("one","four","q"):
        for cal in ("sphere","expanded"):
            for lib in ("sphere","one_only","four_only","expanded"):
                block=[r for r in rows if (r["age"],r["source"],r["metric"],r["calibration"],r["library"])==(age,src,"full",cal,lib)]
                assert len(block)==4
                print(age,src,cal,lib,*[sum(r[k] for r in block) for k in ("correct","wrong","both","neither")])
