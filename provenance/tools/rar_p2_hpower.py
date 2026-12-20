"""Compare detection probabilities across haloes on identical draws."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

data = np.load("delta.npz", allow_pickle=False)
with Path("structure.csv").open() as f:
    rows = {(r["sample"],r["feature"],r["fit"],r["injected"]):r for r in csv.DictReader(f)}
rng = np.random.default_rng(21122061)
samples = ["m11q_m11i","m11i_m11e","m11q_m11e","m11q_m11i_m11e"]
report = []
def bootstrap(n):
    return np.vstack([np.arange(n),rng.integers(n,size=(2000,n))])

for subset in samples:
    sample = "constant_sfr_broad_"+subset
    models = ["QUMOND","NFW"]+subset.split("_")
    control = sample+"_lines_NFW"
    if control+"_cal" not in data:
        continue
    ic = bootstrap(data[control+"_cal"].shape[1])
    it = bootstrap(data[control+"_test"].shape[1])
    k = int(np.ceil(.95*(1+ic.shape[1])))-1
    estimates = {}
    for feature in ("moment","lines","outer"):
        for j,fit in enumerate(models[1:],1):
            tag = sample+"_"+feature+"_"+fit
            cal = data[tag+"_cal"]
            cut = np.partition(cal[:,ic],k,axis=-1)[:,:,k].max(axis=0)
            val = data[tag+"_test"]
            def rate(i):
                a = (val[i][it]>cut[:,None]).mean(axis=1)
                label = (models+["smooth_Q","smooth_halo"])[i]
                old = rows[sample,feature,fit,label]
                assert abs(a[0]-float(old["fraction"]))<1.e-12
                return a
            q,h,u,v = [rate(i) for i in (0,j,-2,-1)]
            estimates[feature,fit] = (.5*(q+h),.5*(u+v),q,h,u,v)
    for feature in ("moment","lines","outer"):
        for fit in models[1:]:
            a,b,q,h,u,v = estimates[feature,fit]
            fields = dict(detection=a,false_alarm=b,q=q,halo=h,smooth_Q=u,smooth_halo=v,
                          minus_NFW=a-estimates[feature,"NFW"][0],
                          minus_moment=a-estimates["moment",fit][0],
                          minus_outer=a-estimates["outer",fit][0])
            row = dict(sample=subset,feature=feature,fit=fit,cal=ic.shape[1],test=it.shape[1])
            for name,z in fields.items():
                row[name] = z[0]
                row[name+"_lo"],row[name+"_hi"] = np.quantile(z[1:],[.025,.975])
            report.append(row)
assert len(report)==39
with open("summary.csv","x") as f:
    w = csv.DictWriter(f,fieldnames=list(report[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(report)

plt.rcParams.update({"font.size":10,"pdf.fonttype":42})
fig,axes = plt.subplots(1,2,figsize=(7.6,4.8),sharey=False)
fig.subplots_adjust(left=.035,bottom=.17,right=.98,top=.98,wspace=0)
for ax,subset in zip(axes,samples[:2]):
    labels = ["NFW"]+subset.split("_")
    y = np.arange(3)[::-1]
    for offset,feat,color,marker,label in [
        (.22,"lines","#215893","o","All annuli"),
        (0.,"outer","#c05a15","s","Outer two"),
        (-.22,"moment","#238174","^","First moments")]:
        r = [a for a in report if a["sample"]==subset and a["feature"]==feat]
        assert labels==[a["fit"] for a in r]
        x,lo,hi = [100*np.array([a["detection"+suffix] for a in r]) for suffix in ("","_lo","_hi")]
        ax.hlines(y+offset,lo,hi,color=color,lw=1.4)
        ax.plot(x,y+offset,marker,ms=4,color=color,label=label)
    ax.set(xlim=(-1,36),ylim=(-.55,3.85),xticks=[0,10,20,30],xlabel="Detection rate (%)")
    ax.set_yticks(y,[])
    for yy,lab in zip(y,labels):
        ax.text(.965,yy,lab,transform=ax.get_yaxis_transform(),ha="right",va="center")
    ax.tick_params(direction="in",right=True,top=True,labelleft=True)
    ax.text(.04,.96,subset.replace("_"," / ")+"\n"+str(r[0]["test"])+" draws",
            va="top",transform=ax.transAxes)
    ax.legend(loc="upper right",frameon=False,handletextpad=.25,handlelength=1)
    ax.axvline(5,ymax=.70,color=".65",linestyle=":",lw=.8,zorder=0)
for ext in ("pdf","png"):
    fig.savefig("comparison."+ext,dpi=180)
print("CONTRAST_INTERVALS_VERIFIED")
