"""Display gas perturbations and finite force responses for one simulated galaxy."""
from csv import DictReader
import numpy as np
import matplotlib.pyplot as plt


def read(name):
    with open(name+".csv") as f:
        return list(DictReader(f))


m = read("annuli")
data = read("transfer")
assert len(m)==10 and len(data)==45
edges = [float(row["start"]) for row in m] + [float(m[-1]["end"])]
delta = np.array([float(row["gas_msun"])*float(row["change"]) for row in m])
assert abs(delta.sum())<1.e-4
plt.rcParams.update({"font.size":10.5,"pdf.fonttype":42})
fig, (a,b) = plt.subplots(1,2,figsize=(8.8,3.9))
a.bar(edges[:-1],delta/1e7/np.diff(edges),width=np.diff(edges),align="edge",
      color=np.where(delta>0,"#147273","#b54c20"), edgecolor="white",linewidth=.6)
a.axhline(0,c=".4",lw=.7)
for r in [8.255745212713983,10.25]:
    a.axvline(r,ymax=.885,ls=":",color=".2",lw=1.)
a.set(xlim=(-.2,20.2),ylim=(-1.35,1.85),xlabel="Cylindrical radius (kpc)",
      ylabel=r"$\Delta M_{\rm gas}/\Delta R$ ($10^7\ M_\odot$ kpc$^{-1}$)")
a.set_xticks(np.arange(0,21,4))
a.text(.04,.95,"m11b   Positive perturbation",transform=a.transAxes,va="top")
b.axhline(0,c=".5",lw=.7)
samples = ["fixed_minus","base","fixed_plus"]
for key,label,colour,mark in (("original","QUMOND","#174880","o"),
                             ("exponential","QUMOND (exp)","#ae5080","s"),
                             ("halo","Fixed FIRE-2 halo","#187875","^")):
    for n, offset in ((256,-.09),(384,0),(512,.09)):
        t = [next(row for row in data if int(row["n"])==n and row["run"]==run and row["model"]==key)
             for run in samples]
        vals = np.array([float(row["dex"]) for row in t])
        np.testing.assert_allclose(vals-vals[1],[float(row["change"]) for row in t],atol=1.e-13)
        b.plot(np.arange(-1,2)+offset+{"original":-.022, "exponential":.022, "halo":0}[key],1000*(vals-vals[1]),marker=mark,color=colour,
               mfc=colour if n==512 else "white",ls="none",ms=4.6 if n==512 else 3.7,
               label=label if n==512 else None)
b.set(xticks=[-1,0,1],xticklabels=["Minus","Original","Plus"],xlim=(-1.28,1.28),
      xlabel="Gas distribution", ylabel=r"Change in $\log_{10}(g_2/g_1)$ ($10^{-3}$ dex)")
lo,hi=b.get_ylim()
b.set_ylim(lo-.05*(hi-lo),hi+.36*(hi-lo))
b.legend(loc="upper left",frameon=False,borderaxespad=.4,handletextpad=.3,labelspacing=.23)
for panel in (a,b):
    panel.tick_params(direction="in",top=True,right=True)
fig.subplots_adjust(left=.093,right=.98,wspace=.27,bottom=.16,top=.975)
for ext in ("png","pdf"):
    fig.savefig("response."+ext,dpi=155)
print("GAS_FIGURE_VERIFIED")
