"""Compare the direction of the change in the inward QUMOND enhancement."""
import csv
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

t = np.genfromtxt("measurements.csv", delimiter=",", dtype=None, names=True, encoding="utf8")
trends = []
lines = []
for sigma in (0,1.5,2.5):
    for solver,n in [("volume",256)] if not sigma else [("volume",256),("fourier",256),("volume",512),("fourier",512)]:
        p = t[(t["sigma"]==sigma)&(t["solver"]==solver)&(t["n"]==n)]
        a,b = [p[p["r"]==r] for r in (2,4)]
        for rec in (a,b):
            np.testing.assert_array_equal(rec["rank"],np.arange(1,57))
        good = (a["an"]>0)&(b["an"]>0)&(a["aq"]>0)&(b["aq"]>0)
        ds = np.full(len(a),np.nan)
        ds[good] = np.log10(b["ratio"][good]/a["ratio"][good])
        np.testing.assert_allclose(ds[good],np.log10(b["aq"][good]/a["aq"][good])
                                   -np.log10(b["an"][good]/a["an"][good]),atol=1.e-13)
        for h,k,yes,v in zip(a,b,good,ds):
            lines.append(dict(sigma=sigma,solver=solver,mesh=n,rank=h["rank"],positive=int(yes),
                              inner=h["ratio"] if yes else "",outer=k["ratio"] if yes else "",
                              change=v if yes else ""))
        trends.append(ds)
with open("ratios.csv","x") as f:
    wr = csv.DictWriter(f,list(lines[0]),lineterminator="\n")
    wr.writeheader()
    wr.writerows(lines)

y = np.array(trends)
mask = np.all(np.isfinite(y),axis=0)
assert mask[[1,3]].all()
raw = y[0,mask]
out = dict(all_positive=int(sum(mask)),raw_up=int(sum(raw>0)),raw_down=int(sum(raw<0)),
           positive_each=np.isfinite(y).sum(1).tolist(),raw_up_all_down=int(sum((raw>0)&(y[1:,mask]<0).all(0))),
           raw_down_all_up=int(sum((raw<0)&(y[1:,mask]>0).all(0))),
           ranks_up_down=(np.where(mask&(y[0]>0)&(y[1:]<0).all(0))[0]+1).tolist())
fig,axes = plt.subplots(1,2,figsize=(8.4,4.25),sharex=True,sharey=True)
fig.subplots_adjust(left=.119,right=.985,wspace=0,bottom=.17,top=.98)
lo,hi = min(0,np.nanmin(y[:,mask])),max(0,np.nanmax(y[:,mask]))
for j,(ax,sig) in enumerate(zip(axes,[1.5,2.5])):
    val = y[1+4*j:5+4*j,mask]
    fall,rise = np.all(val<0,0),np.all(val>0,0)
    out[str(sig)] = dict(up=int(sum(rise)),down=int(sum(fall)),ambiguous=int(sum(~(rise|fall))),
                         up_down=int(sum((raw>0)&fall)),down_up=int(sum((raw<0)&rise)),
                         median=float(np.median(val[-1])),raw_median=float(np.median(raw)))
    ax.axvline(0,color=".55",lw=.7,zorder=0,ymax=.78)
    ax.axhline(0,color=".55",lw=.7,zorder=0)
    ax.plot([lo,hi],[lo,hi],ls=":",lw=.8,color=".4",zorder=0)
    ax.vlines(raw,val.min(0),val.max(0),color=".42",lw=.9,zorder=1)
    ax.scatter(raw,val[-1],color="#3b7796",s=15,zorder=2)
    for idx,marker,col in [(1,"s","#c3491b"),(3,"D","#612385")]:
        ax.scatter(y[0,idx],y[4+4*j,idx],s=33,marker=marker,color=col,zorder=3,label=f"Rank {idx+1}")
    ax.text(.04,.94,rf"$\sigma={sig}$ cells",transform=ax.transAxes,va="center",fontsize=10)
    ax.legend(ncol=2,loc="upper left",bbox_to_anchor=(.01,.90),frameon=False,fontsize=10,
              handletextpad=.15,columnspacing=.65)
    ax.set_xlabel("Original source (dex)")
    ax.tick_params(direction="in",top=True,right=True)
    ax.set_xlim(lo-.06*(hi-lo),hi+.06*(hi-lo))
    ax.set_ylim(lo-.06*(hi-lo),hi+.30*(hi-lo))
axes[0].set_ylabel("Smoothed source (dex)")
fig.savefig("trend.png",dpi=155)
fig.savefig("trend.pdf")
print(json.dumps(out,indent=2,allow_nan=False))
