"""Plot conditional precision scales for weak DDO 133 forecast settings."""
import csv
import numpy as np
from scipy.special import ndtri
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
with open("sensitivity.csv") as f:
    rows=list(csv.DictReader(f))
tags=[tuple(r[k] for k in "task light gas mesh pattern drag beam halo ds dc".split()) for r in rows]
if len(tags)!=len(set(tags)) or len(tags)!=6408:
    raise ValueError("Invalid paired sample")
plt.rcParams.update({"font.family":"STIXGeneral","font.size":11,"mathtext.fontset":"stix",
                     "pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes=plt.subplots(1,2,figsize=(8,3.8),sharex=True,sharey=True,gridspec_kw={"wspace":0})
for col,beam in enumerate(("robust","natural")):
    ax=axes[col]
    ax.tick_params(top=True,right=True)
    ax.grid(axis="y",lw=.5,color=".86")
    ax.text(.05,.91,"DDO 133    "+beam.capitalize()+" beam",transform=ax.transAxes)
    for family,color in (("nfw","#126488"),("dc14","#b04217")):
        sample=[r for r in rows if r["beam"]==beam and r["halo"]==family]
        if len(sample)!=1602:
            raise ValueError("Missing grid cells")
        arr=np.array([[float(r[x]) for x in ("spherical","upper","lower","both","strength","amp")] for r in sample])
        if np.min(arr[:,:3]-arr[:,1:4]) < -1e-7 or max(arr[:,4])>.100000001 or max(arr[:,5])>.200000001:
            raise ValueError("Invalid feasible set")
        scales=arr[:,:2]/(2*ndtri(.9))
        print(beam,family,"10/50/90 percentiles",np.percentile(scales,[10,50,90],axis=0).tolist(),"force cap",sum(arr[:,4]>.099999))
        for j,style in enumerate(("-","--")):
            x=np.sort(scales[:,j])
            ax.step(np.r_[0,x,.8],np.r_[1,1-np.arange(1,len(x)+1)/len(x),0],where="post",ls=style,lw=1.6,
                    color=color,label=family.upper()+(" spherical" if not j else " perturbed"))
    ax.set_xlim(0,.8)
    ax.set_ylim(-.04,1.48)
    ax.set_yticks(np.arange(0,1.01,.2))
    ax.set_xticks(np.arange(0,.81,.2),["0" if col==0 else "  0","0.2","0.4","0.6","0.8  " if col==0 else "0.8"])
    ax.set_xlabel(r"Coefficient error $\sigma$ (km s$^{-1}$)")
    ax.legend(frameon=False,ncol=2,loc="upper left",bbox_to_anchor=(.01,.89),handlelength=1.5,columnspacing=.75,handletextpad=.3)
axes[0].get_xticklabels()[-1].set_horizontalalignment("right")
axes[1].get_xticklabels()[0].set_horizontalalignment("left")
axes[0].set_ylabel("Fraction reaching 90% recovery")
fig.subplots_adjust(left=.089,right=.979,top=.985,bottom=.15)
for ext in ("pdf","png"):
    fig.savefig("precision."+ext,dpi=150)
