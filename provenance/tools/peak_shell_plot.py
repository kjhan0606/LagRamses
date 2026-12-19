"""Plot resolution and time-step ratios for the four nested pilot apertures."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator
import numpy as np

data=json.loads(Path("summary.json").read_text())
rows=data["summary"]
x=np.array([s["kpc_h"] for s in rows])
np.testing.assert_allclose(x,[24.4140625,48.828125,97.65625,195.3125])
def ratio(a,b,key):
    y=np.array([r["signal"][a]/r["signal"][b] for r in rows])
    np.testing.assert_allclose(y, [1+r[key] for r in rows],rtol=1e-12)
    assert np.all((y>.56)&(y<4.5))
    return y
early=ratio("early13","early14","spatial_shift_early")
late=ratio("late13","late14","spatial_shift_late")
clock=ratio("early13","half13","time_shift")
plt.rcParams.update({"font.size":10,"font.family":"DejaVu Sans","mathtext.fontset":"dejavusans",
                     "axes.labelsize":10,"xtick.labelsize":10,"ytick.labelsize":10,"legend.fontsize":10,
                     "pdf.fonttype":42,"axes.linewidth":.8})
fig,(a,b)=plt.subplots(1,2,figsize=(7.3,3.45),sharey=True)
fig.subplots_adjust(left=.114,right=.995,top=.985,bottom=.203,wspace=0)
for ax,epoch in ((a,"early14"),(b,"late14")):
    ax.set_xscale("log",base=2)
    ax.set_yscale("log",base=2)
    ax.set_xlim(18,261)
    ax.set_ylim(.55,5.4)
    ax.set_xticks(x,[f"{v:.1f}" for v in x])
    ax.set_yticks([.6,.8,1,1.5,2,3,4,5],["0.6","0.8","1","1.5","2","3","4","5"])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_locator(NullLocator())
    ax.tick_params(which="both",direction="in",top=True,right=True,pad=5)
    ax.axhline(1,ls=(0,(4,3)),lw=.9,color="#586877")
    time=data["runs"][epoch]
    z=1/time["aexp"]-1
    ax.text(.5,.948,rf'$z={z:.2f}$   (step {time["step"]})',ha="center",va="top",
            transform=ax.transAxes)
blue="#145c91"
orange="#ad4711"
for ax,y in ((a,early),(b,late)):
    ax.plot(x,y,"o-",lw=1.5,ms=5,color=blue,label=r"$D_{13}/D_{14}$")
a.plot(x,clock,"s--",lw=1.3,ms=4.5,color=orange,label=r"$D_{13}(\Delta t)/D_{13}(\Delta t/2)$")
a.legend(frameon=False,loc="upper left",bbox_to_anchor=(.03,.855))
b.legend(frameon=False,loc="upper right",bbox_to_anchor=(.99,.855))
for axis,values in ((a,early),(b,late)):
    for i,(r,y) in enumerate(zip(x,values)):
        offset=8 if (i==1 or (axis is a and i>1)) else -15
        if axis is b and i==0: offset=-1
        shift=axis is b and i<2
        axis.annotate(f"{y:.2f}",(r,y),xytext=(9 if shift else 0,offset),
                      textcoords="offset points",ha="left" if shift else "center",color=blue)
a.set_ylabel("Ratio of gas density responses")
fig.text(.55,.046,r"Comoving radius $R$ ($h^{-1}$ kpc)",ha="center")
fig.savefig("shells.pdf",metadata={"CreationDate":None,"ModDate":None})
fig.savefig("shells.png",dpi=170)
