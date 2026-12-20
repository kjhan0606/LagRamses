"""Paired Monte Carlo uncertainty for the m11q transfer to J124433."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = np.load("scores.npz", allow_pickle=False)
with open("rates.csv") as f:
    rates = {(r["prior"], r["library"], r["feature"], r["truth"]):r for r in csv.DictReader(f)}
rng = np.random.default_rng(557291)
priors = ("constant_sfr_broad", "broad_formed_mass")
out = []
for prior in priors:
    nc, nt = [len(d[prior+"_"+k]) for k in ("cal", "test")]
    # Index zero gives the original estimate. The rest resample both splits.
    ic, it = [np.vstack([np.arange(n), rng.integers(n, size=(2000,n))]) for n in (nc,nt)]
    for library in ("matched","all"):
        for feature in ("moment","lines","outer"):
            key = "_".join((prior,library,feature))
            ref = d[key+"_cal_scores"]
            obs = d[key+"_scores"]
            # With continuous scores, p=(1+#cal<=test)/(nc+1) <= .05
            # means test is strictly below the k-th smallest score.
            k = int(np.floor(.05*(nc+1)))
            low = np.stack([np.partition(ref[g,:,g][ic],k-1,axis=1)[:,k-1] for g in range(2)],axis=-1)
            for t,truth in enumerate(d["truths"]):
                a = obs[t][it]
                both = (a<low[:,None,:]).all(axis=-1)
                delta = a[:,:,0]-a[:,:,1]
                halo = delta<=-np.log(10.)
                q = delta>=np.log(10.)
                metrics = dict(strong_NFW=halo, strong_Q=q, reject_both=both,
                               NFW_both=halo&both, acceptable_NFW=halo&(a[:,:,1]>=low[:,None,1]),
                               acceptable_Q=q&(a[:,:,0]>=low[:,None,0]))
                if feature=="moment":
                    if t==0:
                        baseline = {}
                    baseline[t] = both
                metrics["change_both"] = both.astype(float)-baseline[t]
                row = dict(prior=prior,library=library,feature=feature,truth=truth,n=nt)
                old = rates[prior,library,feature,truth]
                for name,mask in metrics.items():
                    v = mask.mean(axis=1)
                    if name in old:
                        np.testing.assert_allclose(v[0],float(old[name]),atol=1.e-12)
                    row[name] = v[0]
                    row[name+"_lo"],row[name+"_hi"] = np.quantile(v[1:],[.025,.975])
                out.append(row)

with open("summary.csv","x") as f:
    w = csv.DictWriter(f,fieldnames=list(out[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(out)

plt.rcParams.update({"font.size":10, "pdf.fonttype":42})
fig,axes = plt.subplots(1,2,figsize=(7.6,3.7),sharey=True)
fig.subplots_adjust(left=.16,bottom=.17,right=.985,top=.98,wspace=0)
for ax,p,title in zip(axes,priors,("Constant SFR","Formed mass")):
    rows = [r for r in out if r["prior"]==p and r["library"]=="matched" and r["feature"]=="lines"][:6]
    assert [r["truth"] for r in rows]==["QUMOND","NFW","monopole","short32","middle32","long32"]
    y = np.arange(6)[::-1]
    for shift,field,color,marker,label in [
        (.15,"strong_NFW","#215893","o","NFW odds ≥10:1"),
        (-.15,"reject_both","#b14c07","s","Both rejected")]:
        x,lo,hi = [np.array([r[field+suffix] for r in rows])*100 for suffix in ("","_lo","_hi")]
        ax.hlines(y+shift,lo,hi,color=color,lw=1.4)
        ax.plot(x,y+shift,marker,ms=4,color=color,label=label)
    ax.set(xlim=(-6,106),ylim=(-.55,7.1),xticks=[0,25,50,75,100],xlabel="Mock spectra (%)")
    ax.set_yticks(y,["QUMOND","NFW","Spherical","Short axis","Middle axis","Long axis"])
    ax.tick_params(direction="in",right=True,top=True)
    ax.text(.04,.95,title.replace(" ","\n"),va="top",transform=ax.transAxes)
    ax.legend(loc="upper right",frameon=False,handletextpad=.2,handlelength=1)
    ax.axhline(3.5,lw=.7,color=".72")
for ext in ("pdf","png"):
    fig.savefig("comparison."+ext,dpi=180)
print("DONOR_INTERVALS_VERIFIED")
