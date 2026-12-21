"""Show translation controls and proper expansion at fixed two-scale matches."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

with np.load("matches.npz",allow_pickle=False) as m, np.load("flow.npz",allow_pickle=False) as f:
    np.testing.assert_array_equal(f["xyz"],m["xyz"])
    n = len(f["xyz"])
    c = {b:np.minimum(f[b+"2"][:,1],f[b+"4"][:,1]) for b in ("l","q")}
    assert np.all(m["neighbours"]==0)
shifts = np.loadtxt("shifts.csv",delimiter=",",skiprows=1,dtype=int)
assert len(shifts)==128 and shifts[0,3]==n and not shifts[0,:3].any()
counts = shifts[1:,3]
plt.rcParams.update({"font.size":10,"pdf.fonttype":42})
fig,(a,b) = plt.subplots(1,2,figsize=(8,3.65))
fig.subplots_adjust(left=.08,bottom=.17,top=.97,right=.98,wspace=.32)
h = a.hist(counts,bins="auto",edgecolor="white",color="#2b7880")[0]
a.set_ylim(0,h.max()*1.40)
a.axvline(n,color="#ad401b",lw=1.8,ymax=.75)
a.text(.5,.95,"Periodic translations",transform=a.transAxes,ha="center",va="top")
a.text(.5,.85,f"Unshifted count = {n}",color="#ad401b",transform=a.transAxes,ha="center",va="top")
a.set(xlabel="Matched grid centres",ylabel="Number of shifts")
b.scatter(c["l"],c["q"],s=7,alpha=.52,color="#2b7880",lw=0)
b.axhline(0,lw=.7,color=".55",zorder=0)
b.axvline(0,lw=.7,color=".55",zorder=0,ymax=.8)
b.set_ylim(top=b.get_ylim()[1]+.29*np.ptp(b.get_ylim()))
b.set(xlabel=r"$C_{\min}$ in $\Lambda$CDM",ylabel=r"$C_{\min}$ in QUMOND")
b.text(.5,.95,"Peculiar infall relative to expansion",transform=b.transAxes,ha="center",va="top")
b.text(.5,.85,r"Both radii contract for $C_{\min}>1$",transform=b.transAxes,ha="center",va="top")
for ax in (a,b):
    ax.tick_params(direction="in",right=True,top=True)
fig.savefig("sites.png",dpi=150)
fig.savefig("sites.pdf")
print(json.dumps(dict(n=n,ge=int(sum(counts>=n)),min_C_percentiles={k:np.percentile(x,[0,10,50,90,100]).tolist()
                   for k,x in c.items()},both_infall=int(sum((c["l"]>0)&(c["q"]>0))),
                   both_contract=int(sum((c["l"]>1)&(c["q"]>1)))),indent=2))
