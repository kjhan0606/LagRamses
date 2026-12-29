"""Render the two archived histograms. This script reads no simulation data."""
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

here = Path(__file__).resolve().parent
with gzip.open(here/"joint.json.gz","rt") as f:
    bins = json.load(f)
results = json.loads((here/"catalogue.json").read_text())
style = {"font.size":10, "axes.labelsize":11, "xtick.labelsize":9, "ytick.labelsize":9,
         "pdf.fonttype":42, "axes.linewidth":.8, "axes.edgecolor":"#233544",
         "text.color":"#162d40", "axes.labelcolor":"#162d40",
         "xtick.color":"#233544", "ytick.color":"#233544"}
plt.rcParams.update(style)
fig = plt.figure(figsize=(7.45,3.72))
axs = [fig.add_axes([.121,.170,.343,.735]),fig.add_axes([.567,.170,.343,.735])]
normal = LogNorm(vmin=1,vmax=max(max(map(max,b["hist"])) for b in bins.values()))
for ax,stage in zip(axs,("seed","extend")):
    b = bins[stage]
    t = results["epochs"][stage]
    x,y = b["x"],b["y"]
    arr = np.asarray(b["hist"]).T
    assert arr.sum()==results["side"]**3
    m = ax.imshow(np.ma.masked_equal(arr,0),origin="lower",
        extent=(x[0],x[-1],y[0],y[-1]),aspect="auto",cmap="Blues",
        interpolation="nearest",norm=normal)
    for f in (ax.axvline,ax.axhline):
        f(1,lw=.75,ls=(0,(3,3)),c="#475666",alpha=.9)
    anchor = t["scales"]["4"]["anchor_fields"]
    for key,marker,col,label in [("g451","o","#cc3311","G451"),("q_parent","D","#007755","Q peak")]:
        _,a,_,d = anchor[key]
        ax.plot(a,d,marker=marker,linestyle="none",markerfacecolor=col,
                markeredgecolor="white",markersize=6.4,markeredgewidth=.75,label=label)
    if stage=="seed":
        ax.set_yticks([.9999,1,1.0001],["0.9999","1.0000","1.0001"])
        ax.set_ylabel(r"$\mathcal{D}_{\rm QUMOND}$")
        ax.legend(frameon=False,fontsize=10,loc="lower left",bbox_to_anchor=(.005,.008),
                  labelspacing=.2,handletextpad=.3,handlelength=1.1,borderpad=.26)
    else:
        ax.set_yticks([.95,1,1.05],["0.95","1.00","1.05"])
    ax.set_xlim(x[0],x[-1])
    ax.set_ylim(y[0],y[-1])
    ax.set_xticks([.90,1.,1.1],["0.90","1.00","1.10"])
    ax.tick_params(direction="in",top=True,right=True,length=3,pad=5)
    ax.set_xlabel(r"$\mathcal{D}_{\Lambda{\rm CDM}}$")
    ax.text(.045,.95,r"$z = 99$" if stage=="seed" else r"$z = 58.83$",
            ha="left",va="top",fontsize=10,transform=ax.transAxes)
bar = fig.colorbar(m,cax=fig.add_axes([.928,.170,.015,.735]))
bar.ax.tick_params(labelsize=8,direction="in",which="both",pad=2)
bar.ax.set_title(r"$N$",pad=5,fontsize=10)
fig.savefig(here/"expansion.pdf",dpi=300,metadata={"CreationDate":None})
fig.savefig(here/"expansion.png",dpi=186)
