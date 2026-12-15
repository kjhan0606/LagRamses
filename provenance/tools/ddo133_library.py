"""Add the two finite halo templates in sequence without moving acceptance radii."""
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist

base,out=map(Path,sys.argv[1:])
src=base/"ddo133_blindhalo_1755272/products"
with (src/"counts.csv").open() as f:
    old=list(csv.DictReader(f))
with (base/"ddo133_quadscore_1754708/products/limits.csv").open() as f:
    limits=list(csv.DictReader(f))
X=np.column_stack((np.ones(6),np.log(np.arange(110,166,11)/132)))
rows=[]
with np.load(src/"mock.npz") as test,np.load(base/"ddo133_quadnoise_1754679/products/mock.npz") as prior:
    assert list(test["names"])==["q","sphere","cap30","cap100"]
    assert list(test["ages"])==[35,60,85]
    for tag in ("NA","R"):
        ref=np.stack([prior[f"{tag}_{k}_ref"] for k in (0,9)])
        for metric,P in (("full",np.eye(6)),("local",np.eye(6)-X@np.linalg.pinv(X))):
            radii=np.full((4,2),np.nan)
            for z in limits:
                if (z["tag"],z["metric"],z["library"])==(tag,metric,"expanded"):
                    radii[int(z["fold"]),int(z["side"])]=float(z["radius"])
            assert np.all(radii>0)
            q,h=np.repeat(radii,36,axis=0).T
            def features(a):
                return (P@a[...,3:5]).reshape(-1,12)
            trials=features(test[tag+"_0_trials"])
            def distance(a):
                return cdist(trials,features(a)).min(axis=1).reshape(4,3,144)
            accept=distance(ref[:,0])<=q
            halo=distance(ref[:,1:])<=h
            for level in ("expanded","add30","add100"):
                if level!="expanded":
                    ix=2 if level=="add30" else 3
                    halo |= distance(test[tag+"_0_ref"][ix])<=h
                for i,name in enumerate(test["names"]):
                    for j,age in enumerate(test["ages"]):
                        a,b=accept[i,j],halo[i,j]
                        counts=dict(zip(("q_only","halo_only","both","neither"),
                                        map(np.count_nonzero,(a&~b,b&~a,a&b,~a&~b))))
                        assert sum(counts.values())==144
                        if level=="expanded":
                            row,=[z for z in old if (z["tag"],z["metric"],z["library"],z["source"],int(z["age"]))==(tag,metric,level,name,age)]
                            assert all(int(row[k])==v for k,v in counts.items())
                        rows.append(dict(tag=tag,metric=metric,library=level,source=name,age=age,**counts))
assert len(rows)==144
out.mkdir()
with (out/"paired.csv").open("x",newline="") as f:
    w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
