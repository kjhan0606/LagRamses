"""Plot the signed differential acceleration and the incremental response."""
import json
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

mpl.rcParams.update({"font.size":11,"axes.labelsize":11,"legend.fontsize":11,
                     "axes.spines.top":False,"axes.spines.right":False,
                     "pdf.fonttype":42,"mathtext.fontset":"dejavusans"})
data = json.loads(Path(sys.argv[1]).read_text())
a,b = data["coarse"]["rows"], data["fine"]["rows"]
assert len(a)==16 and len(b)==4
fig,(left,right) = plt.subplots(1,2,figsize=(9.4,3.85))
fig.subplots_adjust(left=.085,bottom=.19,top=.97,right=.98,wspace=.31)
blue,red = "#006a81","#be4a18"
for ax in (left,right):
    ax.tick_params(direction="in")
    ax.grid(axis="y",color="#e6e8e9",linewidth=.65,zorder=0)
    ax.set_axisbelow(True)
left.set(xlim=(-.65,7.65),ylim=(-2.15,4.7),xticks=range(8),xlabel="Long-wave realization",
         ylabel=r"Inward acceleration  ($10^{-3}\,a_0$)")
left.axhline(0,color="#495664",linewidth=1)
for seed in range(8):
    pair = [r for r in a if r["seed"]==seed]
    left.plot([seed,seed],[r["net"]*1000 for r in pair],color="#bbc7ca",linewidth=1.4,zorder=1)
for sign,color,style,label in [(1,blue,"o","Original"),(-1,red,"D","Reversed")]:
    rows = [r for r in a if r["sign"]==sign]
    left.scatter([r["seed"] for r in rows],[1000*r["net"] for r in rows],
                 color=color,marker=style,s=33,label=label,zorder=3)
left.text(.035,.94,"Total QUMOND field",transform=left.transAxes,va="top")
left.legend(loc="upper left",bbox_to_anchor=(.003,.895),ncol=2,frameon=False,
            handletextpad=.2,columnspacing=.7)
right.set(xlim=(.003,.030),ylim=(4,11),xticks=np.arange(.005,.030,.005),
          xlabel=r"Long-wave Newtonian field  ($a_0$)",ylabel="Response relative to zero long modes (%)")
right.text(.96,.94,"Effect of the short modes",transform=right.transAxes,va="top",ha="right")
for records,marker,col,label in [(a,"o",blue,"256³"),(b,"s",red,"512³")]:
    right.scatter([r["long_norm"] for r in records],[100*r["fraction"] for r in records],
                  s=42 if marker=="o" else 85,marker=marker,edgecolors=col,
                  facecolors=col if marker=="o" else "none",linewidths=1.2,label=label)
right.legend(loc="upper right",bbox_to_anchor=(.99,.88),frameon=False,handletextpad=.25)
for ext in ("pdf","png"):
    fig.savefig("peak_response."+ext,dpi=170)
