"""Withhold ages and noise corners when testing non-spherical alternatives."""
from pathlib import Path
from scipy.spatial.distance import cdist
import csv,sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
base,out=map(Path,sys.argv[1:])
with open(base/"ddo133_shellreject_1754654/products/scores.csv") as f:
    old=list(csv.DictReader(f))
X=np.column_stack((np.ones(6),np.log(np.arange(110,166,11)/132)))
corners=np.repeat(np.arange(4),36)
rows=[]; limits=[]; folds=[]
with np.load(base/"ddo133_quadnoise_1754679/products/mock.npz") as data:
    assert list(data["ages"])==[35,60,85] and list(data["names"])==["q","sphere","one","four"]
    for tag in ("NA","R"):
        ref=np.stack([data[f"{tag}_{k}_ref"] for k in (0,9)])
        test=np.stack([data[f"{tag}_{k}_trials"] for k in (0,9)])
        for metric,P in (("full",np.eye(6)),("local",np.eye(6)-X@np.linalg.pinv(X))):
            templates=P@ref[...,3:5]
            trials=(P@test[...,3:5]).reshape(-1,12)
            d=cdist(trials,templates.reshape(-1,12)).reshape(2,4,3,144,2,4,12).min(axis=(4,6))
            assert np.isfinite(d).all()
            for lib,n in (("sphere",2),("expanded",4)):
                dist=np.stack((d[...,0],d[...,1:n].min(axis=-1)),axis=-1)
                ok=np.zeros_like(dist,dtype=bool)
                for fold in range(4):
                    take=corners==fold
                    for side,ids in enumerate(([0],range(1,n))):
                        threshold=max(np.sort(dist[c,i,1,~take,side])[103] for i in ids for c in range(2))
                        ok[:,:,:,take,side]=dist[:,:,:,take,side]<=threshold
                        limits.append(dict(tag=tag,metric=metric,library=lib,fold=fold,side=side,radius=threshold))
                for c,centre in enumerate(("p3","iorio")):
                    for i,name in enumerate(data["names"]):
                        s=int(i>0)
                        for j,age in enumerate(data["ages"]):
                            key=dict(tag=tag,metric=metric,library=lib,centre=centre,source=name,age=age)
                            a,b=ok[c,i,j].T[[s,1-s]]
                            masks=[dist[c,i,j,:,s]<dist[c,i,j,:,1-s],a&~b,b&~a,a&b,~a&~b]
                            def counts(sel):
                                return dict(zip(("forced","correct","wrong","both","neither"),
                                                [int(v[sel].sum()) for v in masks]))
                            total=counts(slice(None))
                            assert sum(total.values())-total["forced"]==144
                            if age==60 and n==2 and i<2:
                                z,=[z for z in old if z["library"]=="both" and z["age"]=="included" and
                                    z["source"]==centre and z["tag"]==tag and z["metric"]==metric and
                                    z["law"]==("q" if i==0 else "positive")]
                                assert all(int(z[k])==v for k,v in total.items())
                            rows.append(dict(**key,**total))
                            for fold in range(4):
                                folds.append(dict(**key,fold=fold,**counts(corners==fold)))
assert len(rows)==192 and len(folds)==768
out.mkdir()
def save(name,table):
    with open(out/(name+".csv"),"x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=table[0],lineterminator="\n")
        w.writeheader()
        w.writerows(table)
save("scores",rows); save("corners",folds); save("limits",limits)
summary=[]
for metric in ("full","local"):
    for age in (35,85):
        for source in ("q","sphere","one","four"):
            for lib in ("sphere","expanded"):
                block=[r for r in rows if (r["metric"],r["age"],r["source"],r["library"])==(metric,age,source,lib)]
                assert len(block)==4
                stats={k:sum(r[k] for r in block) for k in ("forced","correct","wrong","both","neither")}
                summary.append(dict(metric=metric,age=age,source=source,library=lib,**stats))
                print(metric,age,source,lib,*stats.values())
save("summary",summary)
plt.rcParams.update({"font.family":"STIXGeneral","font.size":11,"pdf.fonttype":42})
fig,axs=plt.subplots(1,2,figsize=(9.3,5),sharey=True,gridspec_kw={"wspace":0})
for ax,metric,title in zip(axs,("full","local"),("Full third harmonic","Detrended third harmonic")):
    block=[r for r in summary if r["library"]=="expanded" and r["metric"]==metric]
    ax.text(.035,.935,title,transform=ax.transAxes)
    left=np.zeros(8)
    for key,color in zip(("correct","wrong","both","neither"),("#167c9c","#c75520","#e1bd5d","#b6bec9")):
        frac=np.array([r[key] for r in block])/5.76
        ax.barh(range(8),frac,left=left,height=.7,color=color,label=key.capitalize())
        left+=frac
    np.testing.assert_allclose(left,100)
    ax.legend(loc="upper left",bbox_to_anchor=(.005,.91),ncol=2,frameon=False,labelspacing=.12)
    ax.set_ylim(7.6,-2.85)
    ax.axhline(3.5,color=".55",lw=.6)
    ax.set_xlim(-4,104)
    ax.set_xticks([0,25,50,75,100])
    ax.set_yticks(range(8),[f"{t} Myr   {name}" for t in (35,85) for name in ("QUMOND","Spherical","One zone","Four zones")])
    ax.set_xlabel("Share of injections (%)")
fig.subplots_adjust(left=.20,right=.985,top=.98,bottom=.125)
for ext in ("pdf","png"):
    fig.savefig(out/("age_test."+ext),dpi=145)
