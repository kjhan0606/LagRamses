"""Report the cost of accounting for an uncertain streaming correction."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ic1954_bias import summarize

data = json.loads(Path("errors.json").read_text())
rows = data["records"]
assert len(rows)==5184 and data["checks"]==432
summarize(rows)
angles = [("phase20",-1),("phase10",-1),("phase5",-1),("ideal",1),
          ("phase5",1),("phase10",1),("phase20",1)]
scales = [("scale50",-1),("scale25",-1),("ideal",1),("scale25",1),("scale50",1)]


def stats(error, sign, method, rule):
    selected = [r for r in rows if (r["error"],r["sign"],r["method"])==(error,sign,method)]
    groups = {}
    for r in selected:
        key = (r["view"], r["geometry"], r["sense"], tuple(r["case"]), r["truth"])
        assert key not in groups
        groups[key] = r[rule]
    assert len(groups)==216
    a = np.array([[v for k,v in groups.items() if k[-1]==t] for t in ("newton","qumond","null")])
    assert a.shape==(3,72,4) and (a.sum(axis=2)==128).all() and (a[:,:,3]==0).all()
    t = a.sum(axis=1)
    correct, wrong = np.trace(t[:2,:2]), t[0,1]+t[1,0]
    assert correct + wrong + t[:2,2].sum()==18432
    errors = {k:sum(v[:2])-(v[0] if k[-1]=="newton" else v[1] if k[-1]=="qumond" else 0)
              for k,v in groups.items()}
    peak = max(errors.values())
    return dict(counts=t.tolist(), correct_pct=100*correct/18432, wrong_pct=100*wrong/18432,
                null_pct=100*t[2,:2].sum()/9216, worst=peak,
                worst_groups=[k for k,v in errors.items() if v==peak])


results = {}
for method in ("flow", "flow_geometry"):
    results[method] = group = {}
    for error, sign in angles+scales:
        for rule in ("old","new"):
            group[f"{error}_{sign}_{rule}"] = stats(error, sign, method, rule)
    assert group["ideal_1_old"]==group["ideal_1_new"]==stats("ideal",-1,method,"new")
Path("summary.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
plt.rcParams.update({"font.size":10, "font.family":"serif", "pdf.fonttype":42,
                     "xtick.direction":"in","ytick.direction":"in"})
fig, axs = plt.subplots(2,2,figsize=(7.1,5.0),sharey="row",sharex="col",
                        gridspec_kw={"hspace":0,"wspace":0})
fig.subplots_adjust(left=.112,right=.985,bottom=.11,top=.985)
for col,(keys,x,xlabel) in enumerate(((angles,[-20,-10,-5,0,5,10,20],"Phase error (deg)"),
                                    (scales,[-50,-25,0,25,50],"Amplitude error (%)"))):
    for row,(field,ylabel,yr,ticks) in enumerate((
            ("correct_pct","Correct model (%)",(31,76),[35,45,55,65,75]),
            ("wrong_pct","Wrong model (%)",(-.12,3.18),[0,1,2,3]))):
        ax = axs[row,col]
        ax.set_xlim(1.12*x[0],1.12*x[-1])
        ax.set_xticks(x if col else x[:2]+[0]+x[-2:])
        ax.set_ylim(*yr)
        ax.set_yticks(ticks)
        ax.tick_params(top=True,right=True,pad=3)
        ax.grid(axis="y",color=".89",lw=.5)
        ax.axvline(0,color=".8",lw=.6)
        for rule,color,style,marker,label in (
                ("old","#bc511e","--","o","Assume exact flow"),
                ("new","#076b8d","-","s","Allow for error")):
            y = [results["flow_geometry"][f"{tag}_{s}_{rule}"][field] for tag,s in keys]
            ax.plot(x,y,style,marker=marker,ms=4,color=color,lw=1.35,label=label)
        if col==0:
            ax.set_ylabel(ylabel)
        if row==1:
            ax.set_xlabel(xlabel)
axs[0,0].legend(loc="upper center",frameon=False,borderaxespad=.2,
                labelspacing=.17,handlelength=2.,fontsize=10)
fig.savefig("bias.pdf")
fig.savefig("preview.png",dpi=155)
plt.close(fig)
