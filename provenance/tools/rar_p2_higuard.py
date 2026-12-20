"""Check paired classification decisions and show their dependence on sub-beam emission."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import logsumexp

with open("rates.csv") as f:
    rates = list(csv.DictReader(f))
lp = np.load("scores.npz",allow_pickle=False)["lp"]
original = np.load("original.npz",allow_pickle=False)
constrained, ends = original["lp"], original["ends"]
np.testing.assert_array_equal(lp[:,:,:,:2],constrained[:,:,:,:2])
matched, bands = [], []
cal, test = np.random.default_rng(2026122108).integers(512,size=(2,2000,512))
priors = ["constant_sfr_broad","broad_formed_mass"]
methods = ["map","interpolate","mixture"]
labels = ["Fixed profile", "Flux variation", "Two profiles"]
rows = []
series = {}
for p, prior in enumerate(priors):
    for m, method in enumerate(methods):
        joint = lp[1:,p,m].sum(axis=0)
        delta = (logsumexp(joint[:,:,0],axis=-1)-logsumexp(joint[:,:,1],axis=-1))
        threshold = np.sort(delta[0,1],axis=1)[:,487].max()
        if method == "mixture":
            end = ends[1:,p].sum(axis=0)
            extra = logsumexp(end[:,1,0],axis=-1)-logsumexp(end[:,1,1],axis=-1)
            threshold = max(threshold,np.sort(extra,axis=-1)[:,:,487].max())
        ref = constrained[1:,p,m,2].sum(axis=0)
        constrained_delta = logsumexp(ref[:,0],axis=-1)-logsumexp(ref[:,1],axis=-1)
        detects = delta[1:] > threshold
        # Resample entire simulated surveys, keeping the labels and treatments paired.
        cuts = np.partition(delta[0,1][:,cal],487,axis=-1)[:,:,487].max(axis=0)
        if method == "mixture":
            endpoint_cuts = np.partition(extra[:,:,cal],487,axis=-1)[:,:,:,487].max(axis=(0,1))
            cuts = np.maximum(cuts,endpoint_cuts)
        for s,label in enumerate(("power","false")):
            original = delta[1,s][:,test] > cuts[None,:,None]
            for k in (2,3):
                hit = delta[k,s][:,test] > cuts[None,:,None]
                for name,v,u in (("Q",hit[0],original[0]), ("NFW",hit[1],original[1]),
                                 ("paired",hit.mean(axis=0),original.mean(axis=0))):
                    rate = v.mean(axis=-1)
                    diff = rate-u.mean(axis=-1)
                    lo, hi = np.quantile(rate,[.025,.975])
                    dl, dh = np.quantile(diff,[.025,.975])
                    bands.append(dict(prior=prior,method=method,iterations=(1,8)[k-2],
                                      gravity=name,quantity=label,rate_lo=lo,rate_hi=hi,
                                      change_lo=dl,change_hi=dh))
            # One update on each side. Only the half-beam annular normalization differs.
            paired = detects[1,s].astype(int)-(constrained_delta[s]>threshold)
            shift = paired.mean(axis=0)
            matched.append(dict(prior=prior,method=method,quantity=label,unrestricted=detects[1,s].mean(),
                                constrained=(constrained_delta[s]>threshold).mean(),
                                difference=shift.mean(),mc_se=shift.std(ddof=1)/np.sqrt(len(shift)),
                                flip=np.abs(paired).mean(),change_Q=paired[0].mean(),change_N=paired[1].mean()))
        for g, gravity in enumerate(("Q","NFW")):
            for k, n in enumerate((0,1,8)):
                rec, = [r for r in rates if (r["sample"],r["prior"],r["method"],r["iterations"])
                        == ("primary",prior,method,str(n))]
                for s, label in enumerate(("power","false")):
                    a = detects[0,s,g].astype(int)
                    b = detects[k,s,g].astype(int)
                    value = b.mean()
                    np.testing.assert_allclose(threshold,float(rec["limit"]),rtol=0,atol=1.e-9)
                    if s == 1:
                        assert value == float(rec["guard_Q" if g == 0 else "guard_N"])
                    pair_rate = detects[k,s].mean()
                    assert pair_rate == float(rec["guard_"+label])
                    rows.append(dict(prior=prior,method=method,iterations=n,gravity=gravity,
                                     quantity=label,n=len(a),yes_to_no=sum(a>b),no_to_yes=sum(a<b),
                                     change=(b-a).mean(),paired_mc_se=(b-a).std(ddof=1)/np.sqrt(len(a))))
                    series[p,m,g,k,s] = 100*value
with open("paired.csv","x",newline="") as f:
    w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
assert len(bands) == 72
with open("bands.csv","x",newline="") as f:
    w = csv.DictWriter(f,list(bands[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(bands)
with open("normalization.csv","x",newline="") as f:
    w = csv.DictWriter(f,list(matched[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(matched)
assert len(rows) == 72 and len(matched)==12
for row in rates:
    if row["sample"] != "primary" or row["method"] == "mixture":
        continue
    for s, label in enumerate(("power","false")):
        pair = [r for r in rows if (r["prior"],r["method"],str(r["iterations"]),r["quantity"])
                == (row["prior"],row["method"],row["iterations"],label)]
        assert len(pair)==2
        flips = sum(r["yes_to_no"]+r["no_to_yes"] for r in pair)/1024
        assert flips == float(row[("flip_physical","flip_smooth")[s]])

plt.rcParams.update({"font.size":10,"axes.linewidth":.7,"pdf.fonttype":42})
fig, axes = plt.subplots(2,2,figsize=(8.2,5.1),sharex=True,sharey="row",
                         gridspec_kw={"wspace":0,"hspace":0})
fig.subplots_adjust(left=.092,right=.99,top=.98,bottom=.18)
colors = ["#00718d","#b44109"]
for s in range(2):
    for p, prior in enumerate(priors):
        ax = axes[s,p]
        for m in range(3):
            for g in range(2):
                x = 4*m + np.arange(3)
                y = [series[p,m,g,k,s] for k in range(3)]
                ax.plot(x,y,["o-","s--"][g],ms=4.5,lw=1.15,color=colors[g],
                        mfc=["white",colors[g]][g],label=["QUMOND","NFW"][g] if m==0 else None)
        ax.tick_params(top=True,right=True,direction="in")
        ax.set_xlim(-.7,10.7)
        for x in (3,7):
            ax.axvline(x,color=".85",lw=.7)
        if s == 0:
            ax.set_ylim(0, max(80, max(v for k,v in series.items() if k[-1]==0)+18))
            ax.text(.035,.93,["Constant SFR","Formed mass"][p],ha="left",va="top",transform=ax.transAxes)
            ax.legend(loc="upper right",frameon=False,ncol=2,columnspacing=.9,handlelength=1.5,
                      handletextpad=.4)
        else:
            ax.set_ylim(0, max(10, max(v for k,v in series.items() if k[-1]==1)+1.2))
            ax.axhline(5,color=".4",lw=.8,ls=":",zorder=0)
            ax.set_xticks([4*m+k for m in range(3) for k in range(3)],["0","1","8"]*3)
            for m, label in enumerate(labels):
                ax.text(4*m+1,-.16,label,transform=ax.get_xaxis_transform(),ha="center",va="top")
        if p == 0:
            ax.set_ylabel(["Detection rate (%)","False positives (%)"][s])
fig.text(.54,.025,"Iterations of the brightness correction",ha="center")
for ext in ["png","pdf"]:
    fig.savefig("beam."+ext,dpi=165)
print("PAIRED_BEAM_VERIFIED")
