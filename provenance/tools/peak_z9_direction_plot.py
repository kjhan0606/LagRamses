"""Compare the direction residual at matched sites, density smoothing and aperture."""
import csv
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

t = np.genfromtxt("measurements.csv", delimiter=",", dtype=None, names=True, encoding="utf8")
assert len(t)==1008


def get(sigma,r,method,n):
    p = t[(t["sigma"]==sigma)&(t["r"]==r)&(t["solver"]==method)&(t["n"]==n)]
    np.testing.assert_array_equal(p["rank"],np.arange(1,57))
    return p


def summary(x):
    return np.array([min(x),np.median(x),max(x)])


fig,axes = plt.subplots(2,2,figsize=(7.8,6.5),sharex=True,sharey=True)
fig.subplots_adjust(left=.104,right=.98,bottom=.104,top=.99,hspace=0,wspace=0)
diagnostics = []
out = {}
limit = 0
for i,sigma in enumerate((1.5,2.5)):
    for j,r in enumerate((2,4)):
        ax = axes[i,j]
        v,w,a,b = [get(sigma,r,method,n) for method in ("volume","fourier") for n in (256,512)]
        for field in ("transverse","residual","algebraic","aq","ratio"):
            good = np.logical_and.reduce([np.isfinite(z[field]) for z in (v,w,a,b)])
            x,y,u,q = [z[field][good] for z in (v,w,a,b)]
            for name,val in (("fourier512",q),("mesh_volume",abs(x-y)),("mesh_fourier",abs(u-q)),
                             ("methods256",abs(x-u)),("methods512",abs(y-q))):
                lo,med,hi = summary(val)
                diagnostics.append(dict(sigma=sigma,r=r,metric=field,test=name,n=len(q),low=lo,median=med,high=hi))
        x,y,u,q = [100*z["transverse"] for z in (v,w,a,b)]
        limit = max(limit,max(q),max(x),max(y))
        out[str((sigma,r))] = dict(median_pct=float(np.median(q)),min_pct=float(min(q)),
                                   median_difference_256_pp=float(np.median(abs(x-u))),
                                   median_difference_512_pp=float(np.median(abs(y-q))),
                                   max_difference_512_pp=float(max(abs(y-q))),
                                   median_refine_fourier_pp=float(np.median(abs(u-q))),
                                   closer=int(sum(abs(y-q)<abs(x-u))),
                                   algebraic_pct=float(100*np.median(b["algebraic"])))
        ax.plot(np.vstack([q,q]),np.vstack([x,y]),lw=.6,color=".78",zorder=1)
        ax.scatter(q,x,s=16,facecolor="none",edgecolor="#c15b20",label="256³",zorder=2)
        ax.scatter(q,y,s=13,color="#146c92",label="512³",zorder=3)
        ax.text(.045,.94,rf"$\sigma={sigma},\ R={r}$ cells",transform=ax.transAxes,va="center",fontsize=10)
        if not i and not j:
            ax.legend(loc="upper left",bbox_to_anchor=(.015,.885),frameon=False,fontsize=10,handletextpad=.25)
        if i:
            ax.set_xlabel("Fourier, 512³ (%)")
        if not j:
            ax.set_ylabel("Finite volume (%)")
        ax.tick_params(direction="in",top=True,right=True)
for ax in axes.flat:
    ax.plot([0,limit*1.05],[0,limit*1.05],ls=":",color=".38",lw=.9,zorder=0)
    ax.set(xlim=(-.02*limit,1.08*limit),ylim=(-.02*limit,1.16*limit))
fig.savefig("direction.pdf")
fig.savefig("direction.png",dpi=155)
with open("diagnostics.csv","x") as f:
    w = csv.DictWriter(f,list(diagnostics[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(diagnostics)
print(json.dumps(out,indent=2,allow_nan=False))
