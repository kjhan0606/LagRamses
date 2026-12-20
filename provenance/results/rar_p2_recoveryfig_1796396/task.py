"""Display paired mock recovery under correlated channel noise."""
import csv
from itertools import product

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

with open("joint.csv") as f:
    rows = list(csv.DictReader(f))
scores = np.load("scores.npz",allow_pickle=False)["scores"]
assert scores.shape==(7,2,2,2,3,3,2,1024)
priors = ("constant_sfr_broad","broad_formed_mass")
scenarios = ("physical","smooth","residual")
features = ("moment","lines","outer")
ids = [1,2,3,4,5,6]
results = []
for m,p,fit in product(range(2),range(2),range(2)):
    noise = ("beam_independent_channels","autocorrelation_hanning")[m]
    data = scores[ids,m,p,fit].sum(axis=0)
    hits = .5+.5*np.sign(data)*np.array([1.,-1.])[:,None]
    ok = hits.mean(axis=-2)
    for s,f in product(range(3),range(3)):
        row, = [r for r in rows if (r["sample"],r["mode"],r["truth"],r["fit"],r["contrast"],r["features"])
                ==("primary",noise,priors[p],priors[fit],scenarios[s],features[f])]
        np.testing.assert_allclose(ok[s,f].mean(),float(row["accuracy"]))
        np.testing.assert_allclose(ok[s,f].std(ddof=1)/32,float(row["mc_se"]))
    for label,diff in (("spectral_gain",ok[:,1]-ok[:,0]),("inner_gain",ok[:,1]-ok[:,2])):
        for s,values in enumerate(diff):
            results.append(dict(noise=noise,truth=priors[p],fit=priors[fit],contrast=scenarios[s],
                                effect=label,delta=values.mean(),mc_se=values.std(ddof=1)/32))
with open("paired.csv","w",newline="") as f:
    w = csv.DictWriter(f,list(results[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(results)
plt.rcParams.update({"font.size":10,"axes.linewidth":.7,"pdf.fonttype":42})
fig,axs = plt.subplots(1,2,sharey=True,figsize=(8.5,4.5),gridspec_kw={"wspace":0})
fig.subplots_adjust(left=.24,right=.98,top=.98,bottom=.16)
for panel,ax in enumerate(axs):
    ax.set_xlim(-2,104)
    ax.set_ylim(9,-2.35)
    ax.vlines(50,-.45,9,lw=.9,color=".48",linestyle="--")
    ax.set_yticks(range(9),["Full, moment","Full, line shape","Full, outer",
                             "Smooth, moment","Smooth, line shape","Smooth, outer",
                             "Residual, moment","Residual, line shape","Residual, outer"])
    ax.set_xticks([10,30,50,70,90])
    ax.tick_params(direction="in",top=True,right=True)
    ax.text(.5,.96,("Same stellar prior","Other stellar prior")[panel],
            transform=ax.transAxes,ha="center",va="top")
    for line in [2.5,5.5]:
        ax.axhline(line,lw=.65,color=".82")
    for p in range(2):
        order = [(s,f) for s in scenarios for f in features]
        group = [r for r in rows if r["mode"]=="autocorrelation_hanning" and
                 r["sample"]=="primary" and r["truth"]==priors[p] and r["fit"]==priors[p^panel]]
        assert len(group)==9
        group.sort(key=lambda r:order.index((r["contrast"],r["features"])))
        v,e = [100*np.asarray([float(t[k]) for t in group]) for k in ("accuracy","mc_se")]
        ax.errorbar(v,np.arange(9)+(2*p-1)*.16,xerr=1.96*e,fmt=["o","s"][p],
                    markersize=4.5,elinewidth=1.1,capsize=2,color=["#08678a","#b34600"][p],
                    label=["Constant SFR","Formed mass"][p])
    ax.legend(loc="upper center",bbox_to_anchor=(.5,.92),ncol=2,frameon=False,
              handlelength=1.,handletextpad=.25,columnspacing=.55)
fig.supxlabel("Balanced accuracy in mock spectra (%)",x=.61,y=.035,fontsize=10)
for fmt in ("png","pdf"):
    fig.savefig("recovery."+fmt,dpi=155)
print("MOCK_FIGURE_VERIFIED")
