"""Plot both conditional predictions and quantify the joint radial change."""
import csv
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))

design=json.loads(Path("contract.json").read_text())
draws=np.load("draws.npz")
table=read("all_rings.csv")
plt.rcParams.update({"font.size":10,"legend.fontsize":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes=plt.subplots(2,2,figsize=(8.5,6),sharex="col",sharey="row",height_ratios=[1.3,1])
result=[]
for i,name in enumerate(design["candidate_order"]):
    ax,sub=axes[:,i]
    ax.text(.04,.94,name,transform=ax.transAxes,va="top")
    sub.axhline(0,color=".45",lw=.8)
    for j,(prior,style) in enumerate(zip(("constant_sfr_broad","broad_formed_mass"),("-","--"))):
        rows=[r for r in table if r["name"]==name and r["prior"]==prior and int(r["qumond_inward"])]
        radius=np.array([float(r["radius_beams"]) for r in rows])
        prefix=f"candidate{i}_{prior}"
        q,n=[draws[prefix+"_"+m+"_kms"] for m in ("qumond","nfw")]
        assert q.shape==n.shape==(4096,len(rows))
        delta=q-n
        for values,model,color in ((q,"QUMOND","#006da6"),(n,"NFW","#b6520e")):
            lo,mid,hi=np.percentile(values,[16,50,84],axis=0)
            np.testing.assert_allclose(mid,[float(r[model.lower()+"_p50"]) for r in rows])
            if j==0:
                ax.fill_between(radius,lo,hi,color=color,alpha=.16,lw=0)
            ax.plot(radius,mid,style,color=color,lw=1.6,marker="o" if j==0 else None,ms=3,label=model if j==0 else None)
        lo,mid,hi=np.percentile(delta,[16,50,84],axis=0)
        color=("#503480","#157359")[j]
        sub.fill_between(radius,lo,hi,color=color,alpha=.12,lw=0)
        sub.plot(radius,mid,style,color=color,lw=1.6,marker=("o","s")[j],ms=3,label=("SFR prior","Mass prior")[j])
        for k in (0,1):
            rise=delta[:,-1]-delta[:,k]
            a,b,c=np.percentile(rise,[16,50,84])
            result.append(dict(name=name,prior=prior,inner_beam=radius[k],outer_beam=radius[-1],
                rise_p16=a,rise_median=b,rise_p84=c,
                fraction_negative_to_positive=np.mean((delta[:,k]<0)&(delta[:,-1]>0))))
    ax.set_xlim(0,6)
    ax.set_ylim(0,157)
    sub.set_ylim(-40,45)
    sub.set_xlabel("Radius (beam widths)")
    for panel in (ax,sub):
        panel.tick_params(top=True,right=True)
        panel.grid(axis="y",alpha=.13)
    if i==0:
        for panel in (ax,sub):
            panel.axvspan(0,2,color=".93",zorder=-2)
        ax.legend(loc="center right",frameon=False,bbox_to_anchor=(.99,.65))
        sub.legend(loc="upper right",frameon=False)
        sub.text(1,0,"Outward QUMOND force",ha="center",va="center",rotation=90,color=".3",
                 bbox=dict(facecolor=".93",edgecolor="none",pad=1))
axes[0,0].set_ylabel(r"$V_{\rm c}$ (km s$^{-1}$)")
axes[1,0].set_ylabel(r"$V_{\rm QUMOND}-V_{\rm NFW}$ (km s$^{-1}$)")
fig.subplots_adjust(wspace=0,hspace=0,left=.105,right=.98,bottom=.16,top=.98)
fig.text(.105,.035,"Conditional predictions only. Solid lines use the SFR prior, dashed lines the mass prior.",fontsize=10)
fig.savefig("predictions.pdf")
fig.savefig("predictions.png",dpi=125)
with open("contrast.csv","x") as f:
    writer=csv.DictWriter(f,fieldnames=list(result[0]))
    writer.writeheader()
    writer.writerows(result)
