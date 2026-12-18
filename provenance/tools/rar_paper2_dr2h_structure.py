"""Show intrinsic trends and known-pair recovery for the six-ring candidate."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
plt.rcParams.update({"font.size":10,"axes.linewidth":.8,"xtick.direction":"in",
                     "ytick.direction":"in","pdf.fonttype":42})
blue,red="#174f83","#bd4e21"
with open("shape.csv") as stream:
    rows=list(csv.DictReader(stream))
draws=np.load("draws.npz")
order=np.random.default_rng(20261220).permutation(4096)[2048:3072]
x=np.arange(.5,6)
X=np.column_stack((np.ones(6),x-x.mean()))
fig,axes=plt.subplots(2,2,figsize=(7.4,5.4),sharey="row",
                     gridspec_kw={"wspace":0,"hspace":.33,"height_ratios":[1.3,1]})
fig.subplots_adjust(left=.125,right=.977,bottom=.114,top=.99)
for j,(prior,label) in enumerate([("constant_sfr_broad","Constant SFR prior"),("broad_formed_mass","Formed mass prior")]):
    ax,b=axes[:,j]
    q,h=[draws["candidate1_"+prior+"_"+model+"_kms"][order] for model in ("qumond","nfw")]
    delta=q-h
    residual=delta-(X@np.linalg.lstsq(X,delta.T,rcond=None)[0]).T
    ax.set(xlim=(0,6),ylim=(-49,57),xlabel=r"$R$ (beam widths)")
    ax.set_xticks(x)
    ax.yaxis.set_major_locator(MultipleLocator(20))
    ax.axhline(0,color=".55",lw=.8,ls=":")
    ax.text(.04,.94,label,ha="left",va="top",transform=ax.transAxes,fontsize=10)
    for v,c,symbol,title,case in [(delta,blue,"o","Full difference","full"),
                                  (residual,red,"s","After linear fit","affine")]:
        row,=[r for r in rows if r["prior"]==prior and r["rings"]=="6" and r["contrast"]==case]
        np.testing.assert_allclose(np.median(np.sqrt((v**2).mean(axis=1))),float(row["median_rms_kms"]))
        lo,mid,hi=np.percentile(v,[16,50,84],axis=0)
        ax.fill_between(x,lo,hi,color=c,alpha=.15,lw=0)
        ax.plot(x,mid,"-"+symbol,c=c,label=title,lw=1.45,ms=4)
    if not j:
        ax.legend(loc="lower right",frameon=False,fontsize=10,borderaxespad=.2,labelspacing=.18)
    b.set(xlim=(-.5,3.5),ylim=(45,111),xticks=range(4),xticklabels=["Full","Offset","Linear","Ends"])
    b.set_yticks([50,60,70,80,90,100])
    b.axhline(50,color=".55",lw=.9,ls=":")
    for n,c,symbol,shift in [(6,blue,"o",-.09),(5,red,"s",.09)]:
        y=[100*float(next(r for r in rows if r["prior"]==prior and r["rings"]==str(n) and r["contrast"]==case)["mean_known_pair_accuracy"]) for case in ("full","offset","affine","endpoints")]
        b.plot(np.arange(4)+shift,y,symbol,color=c,ms=5,label=str(n)+" rings")
    b.legend(loc="upper center",frameon=False,ncol=2,fontsize=10,handletextpad=.3,columnspacing=.8,borderaxespad=.25)
    for a in ax,b:
        a.tick_params(right=True,top=True)
axes[0,0].set_ylabel(r"$V_{\rm Q}-V_{\rm NFW}$ (km s$^{-1}$)")
axes[1,0].set_ylabel("Known-pair accuracy (%)")
fig.text(.55,.016,"Velocity contrast",ha="center")
for ext in ("pdf","png"):
    fig.savefig("structure."+ext,dpi=145)
