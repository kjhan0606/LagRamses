"""Calibrate family acceptance on three corners, score the fourth without a forced label."""
from pathlib import Path
import csv,sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
base,out=map(Path,sys.argv[1:])
folders=[base/name/"products" for name in ("ddo133_shellnoise_1754630","ddo133_shellcenter_1754644")]
with open(folders[1]/"scores.csv") as f:
    prior=list(csv.DictReader(f))
names=["p3","iorio"]
X=np.column_stack((np.ones(6),np.log(np.arange(110,166,11)/132)))
corners=np.repeat(np.arange(4),36)
rows=[]; details=[]
for tag in ("NA","R"):
    libs=[]; tests=[]
    for folder in folders:
        with np.load(folder/"recoveries.npz") as z:
            libs.append(z[tag+"_ref"][...,3:5])
            tests.append(z[tag+"_trials"][...,3:5])
    for metric,P in (("full",np.eye(6)),("local",np.eye(6)-X@np.linalg.pinv(X))):
        for title,idx in (("p3",[0]),("iorio",[1]),("both",[0,1])):
            for age in ("included","omitted"):
                lib=P@np.array(libs)[idx]
                if age=="omitted":
                    lib=np.delete(lib,5,axis=2)
                # Axes are source centre, source law, placement, candidate centre, law, time.
                obs=P@np.array(tests)
                d=np.linalg.norm(obs[:,:,:,None,None,None]-lib,axis=(-2,-1)).min(axis=(3,5))
                assert d.shape==(2,2,144,2) and np.isfinite(d).all()
                accept=np.zeros_like(d,dtype=bool)
                for fold in range(4):
                    test=corners==fold
                    for i in range(2):
                        limit=max(np.sort(d[k,i,~test,i])[103] for k in idx)
                        accept[:,:,test,i]=d[:,:,test,i]<=limit
                        details.append(dict(tag=tag,metric=metric,library=title,age=age,fold=fold,law=i,limit=limit))
                for k,src in enumerate(names):
                    for i,law in enumerate(("q","positive")):
                        a,b=accept[k,i].T[[i,1-i]]
                        forced=sum(d[k,i,:,i]<d[k,i,:,1-i])
                        if age=="included":
                            z,=[z for z in prior if (z["tag"],z["metric"],z["source"],z["library"],z["law"])==(tag,metric,src,title,law)]
                            assert forced==int(z["correct"])
                        counts=[int(mask.sum()) for mask in (a&~b,~a&b,a&b,~a&~b)]
                        assert sum(counts)==144
                        rows.append(dict(tag=tag,metric=metric,library=title,age=age,source=src,law=law,
                            forced=forced,correct=counts[0],wrong=counts[1],both=counts[2],neither=counts[3]))
                        if title=="both" or (src=="p3" and title=="iorio" and age=="included" and i==1):
                            print(tag,metric,title,age,src,law,forced,*counts)
out.mkdir()
for name,table in (("scores",rows),("limits",details)):
    with open(out/(name+".csv"),"x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=table[0],lineterminator="\n")
        w.writeheader()
        w.writerows(table)
plt.rcParams.update({"font.family":"STIXGeneral","font.size":11,"pdf.fonttype":42,"xtick.direction":"in"})
fig,axes=plt.subplots(1,2,figsize=(9,4.8),sharey=True,gridspec_kw={"wspace":0})
labels=["  ".join((c,l,a)) for a in ("60 included","60 omitted") for c in ("P3","Iorio") for l in ("QUMOND","Halo")]
for ax,tag in zip(axes,("NA","R")):
    data=[r for r in rows if r["library"]=="both" and r["metric"]=="local" and r["tag"]==tag]
    assert len(data)==8
    ax.text(.04,.94,("Natural" if tag=="NA" else "Robust")+" weighting",transform=ax.transAxes)
    left=np.zeros(8)
    for key,c in (("correct","#167c9c"),("wrong","#c75520"),("both","#e1bd5d"),("neither","#b6bec9")):
        y=np.array([r[key] for r in data])
        ax.barh(np.arange(8),y,left=left,height=.7,color=c,label=key.capitalize())
        left+=y
    assert (left==144).all()
    ax.legend(loc="upper left",bbox_to_anchor=(0,.918),frameon=False,ncol=2,labelspacing=.12)
    ax.axhline(3.5,color=".55",lw=.6)
    ax.set_yticks(np.arange(8),labels)
    ax.set_ylim(7.6,-2.8)
    ax.set_xlim(-5,149)
    ax.set_xticks([0,36,72,108,144])
    ax.set_xlabel("Noise placements")
fig.subplots_adjust(left=.26,right=.98,top=.98,bottom=.12)
for ext in ("pdf","png"):
    fig.savefig(out/("decisions."+ext),dpi=150)
