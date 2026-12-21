"""Summarize host medians, verify matched radial forces and compare gas axes."""
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def read(path):
    return np.genfromtxt(path, names=True, delimiter=",", dtype=None, encoding="utf8")


def write(name, rows):
    with open(name+".csv", "x") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


names = ["m11b","m11c","m11d","m11e","m11h","m11i","m11q","m11v"]
mhd = {"m11c","m11v"}
records, aggregate, values = [], [], {}
for j,host in enumerate(names):
    a = read(f"moments{j}.csv")
    assert all(a["host"]==host) and len(a)==39
    for k in ("raw","stellar"):
        np.testing.assert_allclose(a[k],a[k+"_vertical"]+a[k+"_radial"],atol=1.e-10)
    for h in (2.,3.,4.):
        z = a[a["h"]==h]
        np.testing.assert_array_equal(z["r"],np.arange(4.25,10.5,.5))
        ok = (z["radial"]==1)&(z["neff"]>=100)&(z["positive"]==1)&(z["error"]<.05)
        np.testing.assert_array_equal(ok,z["eligible"])
        v = z[ok]
        values[host,h] = v
        for mode in ("raw","raw_vertical","stellar","stellar_vertical"):
            t = v[mode]
            d = v["native"]
            q = v["Q"]
            assert min(d,default=1)>0 and min(q,default=1)>0
            def med(vec):
                return np.median(vec) if len(vec) else None
            delta = abs(q-d)
            e = abs(t-d)
            raw_rms = v["conditional_rms"]
            assert np.all(raw_rms>=0)
            row = dict(host=host,series="MHD+" if host in mhd else "Core",h=h,mode=mode,n=len(t),
                       nonpositive=sum(t<=0),closer=sum(e<abs(t-q)),resolved=sum(2*e<delta),
                       robust=sum(2*(e+raw_rms)<delta) if mode=="raw" else None,
                       bias=med(t/d-1),mae=med(e/d),separation=med(delta/d),signed=med(q/d-1),
                       matched=med(q/v["matched"]-1),sphere=med(q/v["sphere"]-1),
                       transport=med(abs(v["raw_radial"])/d),rms=med(raw_rms/d),neff=med(v["neff"]))
            records.append(row)
for h in (2.,3.,4.):
    for mode in ("raw","raw_vertical","stellar","stellar_vertical"):
        for label in ("all","Core","MHD+"):
            sub = [x for x in records if x["mode"]==mode and x["h"]==h and (label=="all" or label==x["series"]) and x["n"]]
            r = dict(h=h,mode=mode,series=label,hosts=len(sub))
            for k in ("n","nonpositive","closer","resolved","robust"):
                r[k] = sum(x[k] for x in sub) if mode=="raw" or k!="robust" else None
            for k in ("bias","mae","separation","signed","matched","sphere","transport","rms","neff"):
                r[k] = np.median([x[k] for x in sub]) if sub else None
            r["host_majority"] = sum(2*x["resolved"]>x["n"] for x in sub)
            aggregate.append(r)
write("hosts",records)
write("sample",aggregate)

plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes = plt.subplots(2,4,figsize=(11,5.1),sharex=True,sharey=True,gridspec_kw={"wspace":0,"hspace":0})
lim = 0.
for ax,host in zip(axes.flat,names):
    v = values[host,3.]
    ax.axhline(0,color=".55",lw=.9)
    ax.tick_params(right=True,top=True)
    ax.text(.065,.93,host+(" *" if host in mhd else ""),va="top",transform=ax.transAxes)
    for k,col,mark in [("Q","#BE540D","s"),("raw","#165F8D","o"),("raw_vertical","#848184","x")]:
        r = v["r"]
        y = v[k]/v["native"]-1
        lim = max(lim,max(abs(y),default=0))
        ax.scatter(r,y,marker=mark,color=col,s=14,linewidth=.95)
    ax.set_xticks([5,7,9])
    ax.set_xlim(4.,10.5)
axes[0,0].set_ylim(-lim*1.09,lim*1.65)
for a,(key,col,mark) in zip(axes[0,1:],[("QUMOND","#BE540D","s"),("Stellar estimate","#165F8D","o"),("No radial term","#848184","x")]):
    a.legend(handles=[Line2D([],[],marker=mark,ms=4.,ls="none",color=col,label=key)],
             loc="upper right",borderaxespad=.65,handletextpad=.2,frameon=False)
fig.supxlabel("Cylindrical radius (kpc)",fontsize=10,y=.02)
fig.supylabel("Fractional difference from native gravity",fontsize=10,x=.005)
fig.subplots_adjust(left=.078,right=.992,bottom=.115,top=.97)
for ext in ("png","pdf"):
    fig.savefig("recovery."+ext,dpi=165)
print("ZRECOVERY_VERIFIED")
