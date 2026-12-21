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
records, combined, data = [], [], {}
for j,host in enumerate(names):
    a = read(f"joint{j}.csv")
    assert len(a)==39 and all(a["host"]==host)
    for h in (2.,3.,4.):
        b = a[a["h"]==h]
        assert len(b)==13
        x = b[b["eligible"]==1]
        data[host,h] = x
        gap = x["signal"]
        d = x["native"]
        np.testing.assert_allclose(gap,x["Q"]-x["matched"],atol=1.e-9)
        for mode in ("raw","stellar","fixed"):
            r = x[mode+"_error"]
            amp = x[mode+"_scale"] if mode!="fixed" else np.ones(len(x))
            if mode!="fixed":
                z = x[mode+"_r"]-x["br"]
                np.testing.assert_allclose(r,x[mode+"_z"]-x["bz"]-x["alpha"]*z,atol=1.e-9)
            def med(y):
                return np.median(y) if len(y) else None
            hit = 2*abs(r)<abs(gap)
            rec = dict(host=host,series="Core" if host not in mhd else "MHD+",h=h,mode=mode,n=len(x),
                       stable=sum(x["stable"]),positive=sum(gap>0),negative_fit=sum(amp<0),
                       half=sum(hit),closer=sum(abs(r)<abs(r-gap)),stable_half=sum(hit&(x["stable"]==1)),
                       bias=med(r/d),mae=med(abs(r)/d),separation=med(abs(gap)/d),signed=med(gap/d),
                       amplitude=med(amp),q_scale=med(x["scale"]))
            records.append(rec)
            if mode=="raw" and h==3.:
                print(rec)
for h in (2.,3.,4.):
    for mode in ("raw","stellar","fixed"):
        for label in ("all","Core","MHD+"):
            sub = [x for x in records if x["mode"]==mode and x["h"]==h and (label=="all" or label==x["series"]) and x["n"]]
            r = dict(h=h,mode=mode,series=label,hosts=len(sub))
            for key in ("n","stable","positive","negative_fit","half","closer","stable_half"):
                r[key] = sum(x[key] for x in sub)
            for key in ("bias","mae","separation","signed","amplitude","q_scale"):
                r[key] = np.median([x[key] for x in sub]) if sub else None
            r["majority"] = sum(2*x["half"]>x["n"] for x in sub)
            combined.append(r)
write("hosts",records)
write("sample",combined)

plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes = plt.subplots(1,3,figsize=(10.2,4.6),sharex=True,sharey=True,gridspec_kw={"wspace":0})
styles = [("separation","#BE540D","s",.18,"Model separation"),("mae","#165F8D","o",-.18,"Stellar error")]
limit = max(x[k] for x in records if x["mode"]=="raw" and x["n"] for k in ("separation","mae"))
for ax,h in zip(axes,(2.,3.,4.)):
    ax.set_xlim(-.035*limit,1.1*limit)
    ax.set_ylim(-.65,9.75)
    ax.set_yticks(range(8),[n+(" *" if n in mhd else "") for n in names[::-1]])
    ax.tick_params(top=True,right=True)
    ax.text(.055,.945,f"$h = {h:g}$ kpc",transform=ax.transAxes,va="top")
    for r in records:
        if r["h"]!=h or r["mode"]!="raw" or not r["n"]:
            continue
        y = 7-names.index(r["host"])
        for k,c,mark,offset,lab in styles:
            ax.plot([0,r[k]],[y+offset]*2,color=c,lw=1.3)
            ax.plot(r[k],y+offset,marker=mark,color=c,ms=4.8,ls="none")
    ax.legend(handles=[Line2D([],[],color=c,marker=m,ms=4.,lw=1.,label=lab) for k,c,m,t,lab in styles],
              loc="upper right",borderaxespad=.9,handlelength=1.,frameon=False)
axes[1].set_xlabel("Median absolute difference / native vertical moment")
for ax in axes:
    ax.xaxis.set_major_locator(plt.MaxNLocator(4,prune="upper"))
fig.subplots_adjust(left=.1,right=.988,bottom=.14,top=.98)
for ext in ("png","pdf"):
    fig.savefig("joint."+ext,dpi=160)
print("JOINT_SUMMARY_VERIFIED")
