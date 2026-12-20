"""Estimate how often omitting a physically allowed halo leads to a false QUMOND preference."""
import csv
import numpy as np
from scipy.special import logsumexp

def read(f):
    with open(f+".csv") as src:
        return list(csv.DictReader(src))

def write(f,rows):
    with open(f+".csv","x") as out:
        w = csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def density(obs, library):
    # Equal prior for either rotation sign. Keep the data norm for
    # the absolute goodness-of-fit test at fixed noise covariance.
    values = []
    for model in library:
        power = .5*((obs**2).sum(1)[:,None]+(model**2).sum(1))
        cross = obs@model.T
        values.append(logsumexp(np.logaddexp(cross,-cross)-power,axis=1)-np.log(2*len(model)))
    return np.array(values).T



import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = np.load("spectra.npz",allow_pickle=False)
models = list(d["models"])
group = [models.index(s) for s in ("QUMOND","NFW","m11i","m11e")]
original = read("transfer")
rows,results,checks = [],[],[]
seeds = 16
fields = [r for r in read("pairs") if r["first"]=="m11i" and r["second"]=="m11e" and r["score"]=="1"]
for field in fields:
    key = field["key"]
    name = field["name"]
    index = int(key.split("_")[0])
    print(name,flush=True)
    raw,valid,signal,C = [d[key+"_"+k] for k in ("raw","valid","real","cov")]
    signal = signal[group]
    n = len(raw)
    keep = valid[group[2:]].all(axis=0)
    train,cal,test = [np.flatnonzero(keep & (np.arange(n)>=a) & (np.arange(n)<b))
                      for a,b in ((0,1024),(1024,1536),(1536,n))]
    assert [len(train),len(cal),len(test)]==[int(field[col]) for col in ("train","cal","test")]
    assert len(set(raw[np.r_[train,cal,test]]))==keep.sum()
    assert np.isfinite(signal[:,keep]).all()
    L = np.linalg.cholesky(C)
    for feature,cols in (("moment",np.arange(0,len(C),7)),("lines",np.arange(len(C))),("outer",np.arange(7,len(C)))):
        inv = np.linalg.inv(np.linalg.cholesky(C[np.ix_(cols,cols)]))
        lib = signal[:,train][:,:,cols]@inv.T
        # Draw zero is an exact replay. The next 16 draws have fresh
        # noise and orientations, conditional on the same latent parameters.
        for trial in range(seeds+1):
            seed = 214330+index-4 if trial==0 else 911500+100*index+trial
            rng = np.random.default_rng(seed)
            noise = rng.normal(size=(n,len(C)))@L.T
            sign = rng.choice([-1.,1.],(n,1))
            def score(ix):
                y = (signal[:,ix]*sign[ix]+noise[ix])[:,:,cols]@inv.T
                return density(y.reshape(-1,len(cols)),lib).reshape(4,len(ix),4)
            ref,obs = score(cal),score(test)
            assert np.isfinite(ref).all() and np.isfinite(obs).all()
            false_q = np.sort(ref[0,:,0])
            ranks = np.searchsorted(false_q,obs[:,:,0],side="right")
            acceptable = (1+ranks)/(len(cal)+1)>.05
            for j in (2,3):
                other = 5-j
                hold = models[group[j]]
                for mode,w in (("NFW",None),("omit",0.),("one_percent",.01),("include",.25)):
                    def ratio(lp):
                        if w is None:
                            return lp[:,:,0]-lp[:,:,1]
                        alt = np.logaddexp(lp[:,:,1]+np.log(.5),lp[:,:,other]+np.log(.5-w))
                        if w>0:
                            alt = np.logaddexp(alt,lp[:,:,j]+np.log(w))
                        return lp[:,:,0]-alt
                    a,b = ratio(ref),ratio(obs)
                    strong = b>=np.log(10.)
                    # Evaluate a worst-case threshold using *all* three
                    # calibration families, including the missing halo.
                    k = int(np.ceil(.95*(len(cal)+1)))-1
                    cutoff = max(np.log(10.),np.sort(a[1:],axis=1)[:,k].max())
                    secure = b>cutoff
                    if trial==0 and mode=="omit":
                        old, = [r for r in original if r["key"]==key and r["feature"]==feature
                                and r["held"]==hold and r["sample"]=="m11i_m11e"]
                        for label,value in (("strong_Q_mix",strong[j]),("strong_Q_accepted",strong[j]&acceptable[j])):
                            assert abs(value.mean()-float(old[label]))<1.e-12
                        checks.append(dict(name=name,feature=feature,held=hold,hits=int(strong[j].sum()),
                                           accepted=int((strong[j]&acceptable[j]).sum()),n=len(test)))
                    if trial>0:
                        rows.append(dict(name=name,feature=feature,held=hold,mode=mode,seed=seed,
                            n=len(test),false_Q=strong[j].mean(),accepted=(strong[j]&acceptable[j]).mean(),
                            power=strong[0].mean(),false_NFW=strong[1].mean(),false_other=strong[other].mean(),
                            cutoff=cutoff,secure_false=secure[j].mean(),secure_power=secure[0].mean(),
                            median_log_ratio=np.median(b[j])))
assert len(checks)==18
for name,feature,held,mode in dict.fromkeys((r["name"],r["feature"],r["held"],r["mode"]) for r in rows):
    group = [r for r in rows if (r["name"],r["feature"],r["held"],r["mode"])==(name,feature,held,mode)]
    assert len(group)==seeds
    row = dict(name=name,feature=feature,held=held,mode=mode,n=group[0]["n"])
    for label in ("false_Q","accepted","power","false_NFW","false_other","cutoff","secure_false","secure_power","median_log_ratio"):
        values = [r[label] for r in group]
        row[label] = np.mean(values)
        row[label+"_min"],row[label+"_max"] = min(values),max(values)
    results.append(row)
write("rates",results)
write("trials",rows)
write("verification",checks)
plt.rcParams.update({"font.size":10,"pdf.fonttype":42})
fig,axes = plt.subplots(1,3,figsize=(9,3.8),sharey=True)
fig.subplots_adjust(left=.145,bottom=.18,right=.985,top=.985,wspace=0)
for ax,field in zip(axes,fields):
    name = field["name"]
    y = np.arange(4)[::-1]
    for shift,feature,color,marker,title in [
        (.14,"lines","#215893","o","All rings"),(-.14,"outer","#bd5616","s","Outer two")]:
        subset = [r for r in results if r["name"]==name and r["feature"]==feature and r["held"]=="m11e"]
        assert [r["mode"] for r in subset]==["NFW","omit","one_percent","include"]
        x,lo,hi = [100*np.array([a["false_Q"+suffix] for a in subset]) for suffix in ("","_min","_max")]
        ax.hlines(y+shift,lo,hi,color=color,lw=1.5)
        ax.plot(x,y+shift,marker,ms=4,label=title,color=color)
    ax.set(xlim=(-6,106),ylim=(-.5,4.55),xticks=[0,25,50,75,100],xlabel="False QUMOND preference (%)")
    ax.set_yticks(y,["NFW alone","Omit m11e","1% m11e","25% m11e"])
    ax.tick_params(direction="in",right=True,top=True)
    ax.text(.04,.96,name.split()[1][:7],va="top",transform=ax.transAxes)
    ax.legend(loc="upper right",frameon=False,handletextpad=.25,handlelength=1)
for ext in ("pdf","png"):
    fig.savefig("comparison."+ext,dpi=180)
print("HALO_OMISSION_VERIFIED")
