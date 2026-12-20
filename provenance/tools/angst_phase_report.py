"""Check the rotation experiments and compare numerical and imaging sensitivity."""
import csv
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load(file):
    with open(file) as fh:
        return list(csv.DictReader(fh))


def span(values):
    v = np.array(list(values))
    assert np.isfinite(v).all()
    return [float(v.min()),float(v.max())]


def record(rows, **kw):
    row, = [p for p in rows if all(p[k]==str(v) for k,v in kw.items())]
    return row


details = load("phase/rings.csv")
sample = load("geometry/results.csv")
assert len(details)==324 and len(sample)==192
fig,axs = plt.subplots(1,2,sharex=True,sharey=True,figsize=(7.25,3.75),
                       gridspec_kw={"wspace":0})
fig.subplots_adjust(top=.98,right=.985,bottom=.16,left=.126)
table = []
for ax,name in zip(axs,["DDO99","DDO190"],strict=True):
    ax.axhline(0,color=".5",ls=":",lw=1)
    for j,r in enumerate([40,72,104]):
        part = [p for p in sample if p["name"]==name and p["arcsec"]==str(r)]
        assert len(part)==32
        a = {k:span(float(p[k]) for p in part) for k in
             ("response","alignment","nonlinearity","phase_span","dv_kms")}
        for w,tag,offset,c in [("natural","Natural",-0.09,"#007780"),("robust","Robust",.09,"#bf5908")]:
            v = np.array([float(p["response"]) for p in part if p["weighting"]==w])*100
            assert v.shape==(16,)
            ax.plot([j+offset]*2,[v.min(),v.max()],color=c,lw=2,zorder=2)
            ax.plot(j+offset,np.median(v),'o',color=c,label=tag if j==0 else None,zorder=3)
        baselines = []
        for ml in (0.5,0.7):
            s = record(part,iso="1_25p5",thickness="0.2",weighting="natural",ml=ml)
            series = {}
            for mode in ("base","fine","wide"):
                def get(change):
                    return record(details, mode=mode, galaxy=name, ml=ml,arcsec=r, change=change)
                g,mean = get("gas4"),get("phase_mean")
                original = get("original")
                bar = float(original["gbar"])
                q = float(original["q"])
                v = np.array([float(get(s)["q"]) for s in ("original","gas90","gas180","gas270")])
                np.testing.assert_allclose(v.mean(),float(mean["q"]),atol=1.e-12,rtol=0)
                response = (q-float(g["q"]))/q
                nonlin = (v.mean()-float(g["q"]))/q
                np.testing.assert_allclose(response,float(g["fraction"]),atol=1.e-12,rtol=0)
                if mode=="base":
                    for k,val in zip(("bar","qumond","response","nonlinearity","phase_span"),
                                     (bar,q,response,nonlin,np.ptp(v)/q),strict=True):
                        np.testing.assert_allclose(float(s[k]),val,atol=1.e-10,rtol=0)
                series[mode] = response
                if mode=="fine":
                    baselines.append(dict(ml=ml,fraction=response,phase_span=np.ptp(v)/q,
                                          nonlinearity=nonlin,dv_kms=float(g["dv_kms"])))
            baselines[-1].update(mesh_change=series["fine"]-series["base"],
                                 box_change=series["wide"]-series["base"])
        ax.plot([j,j],[b["fraction"]*100 for b in baselines],marker="x",color="#323340",
                ls="none",label="Fine grid" if j==0 else None)
        table.append(dict(galaxy=name,arcsec=r,ranges=a,nominal=baselines))
    ax.set_xlim(-.48,2.48)
    ax.set_xticks(range(3),[40,72,104])
    ax.tick_params(direction="in",top=True,right=True,labelsize=10)
    ax.text(.05,.94,name.replace("DDO","DDO "),transform=ax.transAxes,ha="left",va="top",fontsize=10)
lo,hi = axs[0].get_ylim()
axs[0].set_ylim(lo,hi+.50*(hi-lo))
axs[1].legend(loc="upper right",frameon=False,fontsize=10)
fig.supxlabel("Radius (arcsec)",fontsize=10,y=.03)
axs[0].set_ylabel(r"$100\,[g_{\rm Q}(G)-g_{\rm Q}(P G)]\,/\,g_{\rm Q}(G)$",fontsize=10)
for ext in ("png","pdf"):
    fig.savefig("phase."+ext,dpi=160)
print(json.dumps(table,indent=2,allow_nan=False))
