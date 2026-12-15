"""Hold out whole HI noise regions when deciding which model families fit."""
import csv
import numpy as np

corners=np.repeat(np.arange(4),36)
scores=[]
limits=[]
def library(beam,order,full,old):
    idx=slice(3,order+2)
    ref=old[beam+"_full_reference"][1:,:,:,idx].reshape(12,-1)
    obs=old[beam+"_full_trials"][:,:,:,:,idx].reshape(12,144,-1)
    simple=[h+"_"+p for p in ("0_05","5_05","10_02","10_05") for h in ("q","nfw","dc14")]
    expanded=[]
    for p in ("cold","fixed","gradient"):
        ref=np.vstack([ref,full[beam+"_"+p+"_ref"][:,:,idx].reshape(5,-1)])
        obs=np.concatenate([obs,full[beam+"_"+p+"_obs"][:,:,:,idx].reshape(5,144,-1)])
        expanded.extend([h+"_"+p for h in ("q","nfw","dc14","nfw_oval","dc14_oval")])
    names=simple+expanded
    if len(set(names))!=27 or not np.isfinite(obs).all() or not np.isfinite(ref).all():
        raise ValueError("Invalid spectra")
    return ref,obs,names

def evaluate(beam,order,ref,obs,names):
    truth=np.array([n.startswith("q_") for n in names])
    simple=np.arange(len(names))<12
    distances=np.linalg.norm(obs[:,:,None,:]-ref,axis=-1)
    matched=np.linalg.norm(obs-ref[:,None],axis=-1)
    np.testing.assert_allclose(distances[np.arange(len(names)),:,np.arange(len(names))],matched)
    for fold in range(4):
        train=corners!=fold
        test=corners==fold
        if train.sum()!=108 or test.sum()!=36 or np.any(train&test):
            raise ValueError("Invalid block split")
        # Use the 104th of 108 ranked residuals from this template alone.
        cut=np.sort(matched[:,train],axis=1)[:,103]
        if min(cut)<=0:
            raise ValueError("Zero radius")
        for name,rad in zip(names,cut):
            limits.append(dict(beam=beam,order=order,fold=fold,name=name,radius=rad))
        for label,mask in (("simple",simple),("expanded",~simple),("union",np.ones_like(simple))):
            d=distances[:,test,:]
            qmask=mask&truth
            hmask=mask&~truth
            q=np.any(d[:,:,qmask]<=cut[qmask],axis=2)
            h=np.any(d[:,:,hmask]<=cut[hmask],axis=2)
            single=q^h
            forced=d[:,:,qmask].min(axis=2)<d[:,:,hmask].min(axis=2)
            good=q==truth[:,None]
            for i,name in enumerate(names):
                counts=dict(correct=int(sum(single[i]&good[i])),wrong=int(sum(single[i]&~good[i])),
                            neither=int(sum(~q[i]&~h[i])),both=int(sum(q[i]&h[i])))
                if sum(counts.values())!=36:
                    raise ValueError("Incomplete split")
                scores.append(dict(beam=beam,order=order,fold=fold,library=label,
                    input="simple" if simple[i] else "expanded",name=name,
                    family="q" if truth[i] else "halo",forced_wrong=int(sum(forced[i]!=truth[i])),**counts))

with np.load("trials.npz") as full,np.load("previous.npz") as old:
    for beam in ("R","NA"):
        for order in (3,5):
            evaluate(beam,order,*library(beam,order,full,old))

def save(path,rows):
    with open(path,"w") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

assert len(scores)==1296 and len(limits)==432
save("scores.csv",scores)
save("limits.csv",limits)
summary=[]
metrics=("forced_wrong","correct","wrong","neither","both")
for order in (3,5):
    for label in ("simple","expanded","union"):
        for origin in ("simple","expanded"):
            for family in ("q","halo"):
                group=[r for r in scores if (r["order"],r["library"],r["input"],r["family"])==(order,label,origin,family)]
                a=np.array([[r[m] for m in metrics] for r in group])/36
                values=a.mean(axis=0)
                worst=max(np.mean([u["wrong"]/36 for u in group if u["name"]==r["name"] and u["beam"]==r["beam"]]) for r in group)
                summary.append(dict(order=order,library=label,input=origin,family=family,**dict(zip(metrics,values)),max_wrong=worst))
                print(order,label,origin,family,np.round(values,4),"max",round(worst,4))
save("summary.csv",summary)
