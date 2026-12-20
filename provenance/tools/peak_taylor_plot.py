"""Test single- and two-term external fields against full exterior exchanges."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read():
    with open("response.csv") as f:
        data=[{k:(v if k in ("site","inner") else float(v)) for k,v in r.items()}
              for r in csv.DictReader(f)]
    assert len(data)==288
    assert len({tuple(r[k] for k in ("site","inner","r","sigma","cut")) for r in data})==288
    with open("exchange.csv") as f:
        ref={(r["site"],float(r["sigma_cells"]),float(r["radius_cells"])):r
             for r in csv.DictReader(f)}
    for r in data:
        t=ref[r["site"],r["sigma"],r["r"]]
        np.testing.assert_allclose([r["gas"],r["original"],r["gap_before"],r["cdm"]],
            [float(t[k]) for k in ("gas_"+r["inner"],"q"+r["inner"],"fixed_"+r["inner"],"cdm")],
            rtol=1e-8,atol=1e-23)
        np.testing.assert_allclose(r["delta_full"],r["delta_uniform"]+r["delta_tidal"]+
                                   r["interaction"]+r["higher"],rtol=1e-10,atol=1e-24)
    return data

def report(data):
    result={}
    for sample in ("all","l_PP","q_PP","l_MP","q_MM","q_PM","q_MP"):
        for m in ("q","l"):
            rows=[r for r in data if r["inner"]==m and sample in ("all",r["site"])]
            def values(k):
                return np.array([r[k] for r in rows])
            n = np.linalg.norm(values("delta_full"))
            def error(k):
                return np.linalg.norm(values(k)-values("full"))/n
            assert n>0
            before, after = values("gap_before"), values("gap_after")
            stable=[]
            for site in sorted({r["site"] for r in rows}):
                for radius in (2,4,6,8):
                    bins=[r for r in rows if r["site"]==site and r["r"]==radius]
                    assert len(bins)==6
                    if all(r["gap_before"]*r["gap_after"]<0 for r in bins) and len(
                        {np.sign(r["gap_after"]) for r in bins})==1:
                        stable.append([site,radius])
            result[sample+"_"+m]=dict(n=len(rows),stable_reversals=stable,
                changes=int(np.sum(before*after<0)),rms_ms2=n/len(rows)**.5,
                uniform=error("uniform"),combined=error("combined"),tidal=error("tidal"),
                agree_uniform=int(np.sum(values("gap_uniform")*after>0)),
                agree_combined=int(np.sum(values("gap_combined")*after>0)),
                combined_closer=int(np.sum(abs(values("higher")) < abs(values("uniform")-values("full")))))
    return result

def figure(data,analysis):
    plt.rcParams.update({"font.size":10, "font.family":"serif", "mathtext.fontset":"stix",
                         "pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
    fig,axes=plt.subplots(2,2,figsize=(7.25,6.25),sharex="row",sharey="row")
    fig.subplots_adjust(left=.118,right=.99,top=.99,bottom=.094,hspace=.143,wspace=0)
    for i,m in enumerate(("q","l")):
        rows=[r for r in data if r["inner"]==m]
        title = ("QUMOND gas" if m=="q" else r"$\Lambda$CDM gas")
        limit=max(abs(r[k]-r["original"]) for r in rows for k in ("full","uniform","combined"))*1.e12
        for j,kind in enumerate(("uniform","combined")):
            ax=axes[i,j]
            lo,hi=-1.12*limit,1.12*limit
            ax.set_xlim(lo,hi)
            ax.set_ylim(lo,hi)
            ax.plot([lo,hi],[lo,hi],color=".38",lw=.9,ls="--")
            ax.axhline(0,color=".83",lw=.6,zorder=-1)
            ax.axvline(0,color=".83",lw=.6,zorder=-1)
            ax.tick_params(top=True,right=True)
            ax.locator_params(nbins=5,prune="both")
            ax.text(.038,.958,title,transform=ax.transAxes,va="top")
            ax.text(.038,.873,("Uniform field" if not j else "Uniform field + tide"),
                    transform=ax.transAxes,va="top")
            for cut,color,mark in ((28,"#007592","o"),(44,"#bf4c15","^")):
                a=[r for r in rows if r["cut"]==cut]
                x=[1e12*r["delta_full"] for r in a]
                y=[1e12*(r[kind]-r["original"]) for r in a]
                ax.scatter(x,y,s=18,facecolor="none",edgecolor=color,linewidths=.8,marker=mark,
                           label=f"{cut} cells")
            if not j:
                ax.legend(loc="lower right",borderaxespad=.25,handletextpad=.2,frameon=False)
            else:
                ax.text(.95,.055,"Relative error %.1f%%"%(100*analysis["all_"+m][kind]),
                        transform=ax.transAxes,ha="right",va="bottom")
    fig.text(.55,.022,r"Full $\Delta g$ ($10^{-12}$ m s$^{-2}$)",ha="center")
    fig.text(.017,.54,r"Approximate $\Delta g$ ($10^{-12}$ m s$^{-2}$)",va="center",rotation=90)
    fig.savefig("response.pdf")
    fig.savefig("response.png",dpi=146)


data=read()
summary=report(data)
figure(data,summary)
Path("audit.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
