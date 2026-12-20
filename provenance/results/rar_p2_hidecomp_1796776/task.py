"""Check the loss of structure information and paired Monte Carlo uncertainty."""
import csv
import numpy as np
from scipy.special import logsumexp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


lp = np.load("projected.npz",allow_pickle=False)["lp"]
fields, rates = read("fields"), read("rates")
cal,test = np.random.default_rng(761844).integers(512,size=(2,2000,512))
rows, points = [], {}
priors = ("constant_sfr_broad","broad_formed_mass")
methods = ("original","first","energy95")
for p,prior in enumerate(priors):
    base = {}
    for m,method in enumerate(methods):
        joint = lp[:,p,m].sum(axis=0)
        score = logsumexp(joint[:,:,0],axis=-1)-logsumexp(joint[:,:,1],axis=-1)
        cut = np.sort(score[:3,1],axis=-1)[:,:,487].max()
        cuts = np.partition(score[:3,1][:,:,cal],487,axis=-1)[:,:,:,487].max(axis=(0,1))
        for t,n in enumerate((0,1,8),3):
            rec, = [r for r in rates if r["sample"]=="primary" and r["prior"]==prior
                    and r["method"]==method and int(r["iterations"])==n]
            np.testing.assert_allclose(cut,float(rec["cut"]))
            for s,stat in enumerate(("power","false")):
                frac = (score[t,s]>cut).mean(axis=-1)
                draws = (score[t,s][:,test]>cuts[None,:,None]).mean(axis=-1)
                for g,label in enumerate(("Q","N","both")):
                    key = stat if g==2 else stat+"_"+label
                    value = frac.mean() if g==2 else frac[g]
                    assert value == float(rec[key])
                    v = draws.mean(axis=0) if g==2 else draws[g]
                    if m == 0:
                        base[n,key] = v
                    lo,hi = np.quantile(v,[.025,.975])
                    dl,dh = np.quantile(v-base[n,key],[.025,.975])
                    rows.append(dict(prior=prior,method=method,iterations=n,quantity=key,
                                     rate=value,lo=lo,hi=hi,change_lo=dl,change_hi=dh))
                    points[p,m,n,key] = (value,lo,hi)
with open("intervals.csv","x",newline="") as f:
    w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

plt.rcParams.update({"font.size":10,"axes.linewidth":.7,"pdf.fonttype":42})
fig = plt.figure(figsize=(10,4.25))
left = fig.add_axes([.095,.175,.26,.80])
ax = fig.add_axes([.49,.175,.235,.80])
right = fig.add_axes([.725,.175,.255,.80],sharey=ax)
for p,prior in enumerate(priors):
    color = ("#006880","#ab410a")[p]
    marker = ("o","s")[p]
    style = dict(color=color, marker=marker, ms=4.7, mfc=("white",color)[p], ls="none")
    offset = (p-.5)*.31
    chosen = [r for r in fields if r["prior"]==prior and r["quantity"]=="false"
              and r["gravity"]=="NFW" and r["iterations"]=="8"]
    assert len(chosen)==6
    names = [r["name"].split()[1][:7] for r in chosen]
    v = np.array([float(r["contribution"]) for r in chosen])
    np.testing.assert_allclose(v.sum(),float(chosen[0]["all_changed"])-float(chosen[0]["base"]))
    left.plot(100*v,np.arange(6)+offset,label=("Constant SFR","Formed mass")[p],**style)
    for panel,stat in ((ax,"false"),(right,"power")):
        for m in range(3):
            for g,label in enumerate(("Q","N")):
                value,lo,hi = np.array(points[p,m,8,stat+"_"+label])*100
                y = 2*m+g+offset
                panel.hlines(y,lo,hi,color=color,lw=1.25)
                panel.plot(value,y,**style)
for panel in (left,ax,right):
    panel.tick_params(direction="in",top=True,right=True)
    panel.set_ylim(5.6,-2.3)
    panel.set_yticks(range(6))
    for y in (1.5,3.5):
        if panel != left:
            panel.axhline(y,color=".84",lw=.8)
left.vlines(0,-.5,5.6,color=".57",lw=.9,zorder=0)
left.set_yticklabels(names)
left.set_xlim(-1.4,4.9)
left.set_xlabel("Change (percentage points)")
left.legend(loc="upper left",frameon=True,facecolor="white",framealpha=1,edgecolor="none",
            handlelength=1.,borderpad=.12,handletextpad=.35)
ax.set_yticklabels(["All / Q","All / NFW","−1 / Q","−1 / NFW","−95% / Q","−95% / NFW"])
ax.set_xlim(-1, max(20,100*max(v[2] for k,v in points.items() if k[2]==8 and "false" in k[3])+1.))
ax.vlines(5,-.5,5.6,color=".4",linestyle=":",zorder=0)
ax.set_xticks([0,5,10,15])
ax.set_xlabel("False positives (%)")
right.set_xlim(-3,100)
right.set_xticks([10,30,50,70,90])
right.tick_params(labelleft=False)
right.set_xlabel("Detection rate (%)")
for panel,label in ((ax,"Smooth contrast"),(right,"Full contrast")):
    panel.text(.5,.88,label,ha="center",va="center",transform=panel.transAxes)
fig.savefig("sensitivity.png",dpi=155)
fig.savefig("sensitivity.pdf")
print("HI_INTERVALS_VERIFIED")
