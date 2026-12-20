"""Visual check of false positives and power after marginalizing a brightness gradient."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

with open("rates.csv") as f:
    rows = list(csv.DictReader(f))
stats = np.load("statistics.npz",allow_pickle=False)
cases = ["flat","positive","negative","random"]
labels = ["No gradient","Outward increase","Outward decrease","Random gradient"]
priors = ["constant_sfr_broad","broad_formed_mass"]
plt.rcParams.update({"font.size":10,"axes.linewidth":.7,"pdf.fonttype":42})
fig,axs = plt.subplots(1,2,figsize=(8.3,3.95),sharey=True,gridspec_kw={"wspace":0})
fig.subplots_adjust(left=.192,right=.984,top=.97,bottom=.16)
for k,ax in enumerate(axs):
    for method,p in [(0,0),(0,1),(1,0),(1,1)]:
        data = stats["primary_"+priors[p]+"_"+str(method)]
        cal = 3 if method else 0
        threshold = np.sort(data[cal,1,:,:512],axis=1)[:,487].max()
        rates = []
        for j,case in enumerate(cases):
            row, = [r for r in rows if (r["sample"],r["prior"],r["marginal"],r["calibration"],r["case"])
                    ==("primary",priors[p],str(method),cases[cal],case)]
            np.testing.assert_allclose(threshold,float(row["threshold"]))
            rate = (data[j,1-k,:,512:]>threshold).mean()
            np.testing.assert_allclose(rate,float(row["false" if k==0 else "power"]))
            rates.append(100*rate)
        color=["#ad4600","#00698d"][method]
        ax.plot(rates,np.arange(4)+(.14*(2*method-1))+.052*(2*p-1),
                ["o","s"][p],ms=5.1,mfc=["white",color][p],mec=color,
                label=["Fixed","Marginalized"][method]+" / "+["SFR","mass"][p])
    ax.set_xlim(-2,66)
    ax.set_ylim(3.52,-1.98)
    ax.set_xticks([0,10,20,30,40,50,60])
    ax.set_yticks(range(4),labels)
    ax.tick_params(direction="in",top=True,right=True)
    ax.set_xlabel(["False positives (%)","Detection rate (%)"][k])
    for y in [.5,1.5,2.5]:
        ax.axhline(y,color=".87",lw=.7)
    if k==0:
        ax.vlines(5,-.42,3.52,lw=1,color=".45",linestyle="--",zorder=0)
    ax.legend(loc="upper center",ncol=2,frameon=False,handlelength=1.,
              handletextpad=.22,columnspacing=.6,borderaxespad=.9)
for fmt in ("png","pdf"):
    fig.savefig("gradient."+fmt,dpi=160)
print("GRADIENT_FIGURE_VERIFIED")
