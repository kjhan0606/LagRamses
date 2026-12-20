"""Estimate simulation errors from paired calibration and test draws."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

data = np.load("scores.npz",allow_pickle=False)
lp,ends = data["lp"],data["ends"]
with open("rates.csv") as f:
    source = list(csv.DictReader(f))
rng = np.random.default_rng(21122026)
n = 512
cal, test = rng.integers(n,size=(2,2000,n))
priors = ("constant_sfr_broad","broad_formed_mass")
methods = ("map","interpolate","mixture")
cases = ("zero","one","four")
rows = []
def contrast(j):
    # Input: case x injected structure x fitted structure x gravity x draw x fitted gravity
    a,b = [np.logaddexp.reduce(j[:,:,fit],axis=-1) for fit in range(2)]
    return a-b

for i in range(7):
    # Both priors must use the same emitting region for the shared operator.
    with open("selection.csv") as f:
        records = [r for r in csv.DictReader(f) if int(r["index"])==i]
    assert len(records)==2 and {r["prior"] for r in records}==set(priors)
    assert len({(r["name"],r["strength"],r["batch"]) for r in records})==1

for sample,ids in (("primary",[1,2,3,4,5,6]),("no_pilot",[1,2,3,5,6])):
    for p,prior in enumerate(priors):
        for m,method in enumerate(methods):
            delta = contrast(lp[ids,p,m].sum(axis=0))
            ref = delta[0,1]
            if m==2:
                alt = contrast(ends[ids,p].sum(axis=0))
                ref = np.concatenate((ref,*alt[:,1]),axis=0)
            assert ref.shape[1] == n
            cut = np.partition(ref,487,axis=1)[:,487].max()
            # Use the same draw indices across gravity labels, methods,
            # force profiles and brightness weights in each bootstrap.
            cuts = np.maximum.reduce([np.partition(v[cal],487,axis=1)[:,487] for v in ref])
            for k,case in enumerate(cases,1):
                orig, = [r for r in source if (r["sample"],r["prior"],r["method"],r["case"])
                         ==(sample,prior,method,case)]
                np.testing.assert_allclose(cut,float(orig["limit"]),atol=1.e-9)
                row = dict(sample=sample,prior=prior,method=method,case=case,cut=cut)
                for s,stat in enumerate(("power","false")):
                    rates = (delta[k,s]>cut).mean(axis=-1)
                    np.testing.assert_allclose(rates.mean(),float(orig["guard_"+stat]))
                    if s:
                        np.testing.assert_allclose(rates,[float(orig["guard_"+q]) for q in ("Q","N")])
                    boot = np.stack([(v[test]>cuts[:,None]).mean(axis=1) for v in delta[k,s]])
                    for j,tag in enumerate(("Q","N","both")):
                        label = stat+"_"+tag
                        row[label] = rates[j] if j<2 else rates.mean()
                        dist = boot[j] if j<2 else boot.mean(axis=0)
                        row[label+"_lo"],row[label+"_hi"] = np.quantile(dist,[.025,.975])
                    if k==1:
                        if s==0:
                            baseline = {}
                        baseline[stat] = rates.mean(),boot.mean(axis=0)
                    val,dist = baseline[stat]
                    row[stat+"_change"] = rates.mean()-val
                    row[stat+"_change_lo"],row[stat+"_change_hi"] = np.quantile(boot.mean(axis=0)-dist,[.025,.975])
                rows.append(row)
assert len(rows)==36
with open("intervals.csv","w",newline="") as f:
    w=csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

plt.rcParams.update({"font.size":10,"axes.linewidth":.7,"pdf.fonttype":42})
fig,axs = plt.subplots(1,2,figsize=(8.3,4.85),sharey=True,gridspec_kw={"wspace":0})
fig.subplots_adjust(left=.22,right=.987,top=.985,bottom=.14)
names = ["Map","Gaussian","Mixture"]
ticks = [4*m+k for m in range(3) for k in range(3)]
labels = [f"{name}, {k}" for name in names for k in (0,1,4)]
for panel,ax in enumerate(axs):
    stat = ("power","false")[panel]
    xmax = 75 if panel==0 else 15
    vals = [r[stat+"_both_hi"]*100 for r in rows if r["sample"]=="primary"]
    xmax = max(xmax, int(np.ceil((max(vals)+2)/5)*5))
    ax.set_xlim(-.025*xmax,xmax)
    ax.set_ylim(10.8,-2.6)
    ax.set_yticks(ticks,labels)
    ax.set_xticks(np.arange(0,xmax,15 if panel==0 else 3))
    ax.tick_params(direction="in",top=True,right=True)
    ax.set_xlabel(["Detection rate (%)","False positive rate (%)"][panel])
    if panel:
        ax.vlines(5,-.6,10.7,color=".45",lw=1,ls="--")
    for y in (3,7):
        ax.axhline(y,color=".8",lw=.7)
    for p,prior in enumerate(priors):
        chosen = [r for r in rows if r["sample"]=="primary" and r["prior"]==prior]
        tag = stat+"_both"
        a,b,c = np.array([[r[tag+k] for r in chosen] for k in ("_lo","","_hi")])*100
        y = np.array(ticks)+(.16 if p else -.16)
        color = ["#115B87","#B94C20"][p]
        ax.hlines(y,a,c,color=color,lw=1.4)
        ax.scatter(b,y,color=color,marker=["o","s"][p],s=22,
                   label=["Constant SFR","Formed mass"][p])
    if panel==0:
        ax.legend(loc="upper left",fontsize=10,frameon=False,ncol=1,
                  handletextpad=.4,labelspacing=.32)
    else:
        ax.text(.05,.947,"Six groups, simulated spectra",va="center",transform=ax.transAxes)
        ax.text(.05,.892,"Dashed line at 5%",va="center",transform=ax.transAxes)
fig.savefig("beam.png",dpi=150)
fig.savefig("beam.pdf")
print("INTRABEAM_MC_VERIFIED")
