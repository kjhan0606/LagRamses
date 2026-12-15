"""Check all mock decisions from signed distances and plot the preselected comparisons."""
from collections import defaultdict
import csv
import gzip
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def check(root):
    groups = defaultdict(list)
    keys = set()
    with gzip.open(root/"trials.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            key = tuple(r[k] for k in ("galaxy","control","mode","offset","map","pa","frame","model"))
            if key in keys:
                raise ValueError("Duplicated trial")
            keys.add(key)
            groups[key[:4]].append(r)
            if r["status"] != "valid":
                if r["gap"] or r["correct"] or r["streaming_correct"]:
                    raise ValueError("Decision on an unavailable spectrum")
                continue
            z = float(r["gap"])/float(r["unit_noise"])
            for k, noise in zip(("p025","p050","p100","p200"), (.25,.5,1.,2.)):
                expected = math.erfc(-z/(noise*math.sqrt(2)))/2
                if abs(expected-float(r[k])) > 1.e-12:
                    raise ArithmeticError("Incorrect probability")
            if not all(0 <= int(r[k]) <= 4096 for k in ("correct","streaming_correct")):
                raise ArithmeticError("Invalid trial count")
    if len(groups) != 42 or len(keys) != 8568:
        raise ValueError("Missing cases")
    with (root/"summary.csv").open() as f:
        result = []
        for row in csv.DictReader(f):
            ident = ("galaxy","control","mode","offset")
            cases = groups.pop(tuple(row[k] for k in ident))
            valid = [r for r in cases if r["status"]=="valid"]
            counts = dict(total=len(cases), valid=len(valid),
                          wrong=sum(float(r["gap"])<=0 for r in valid),
                          no_tracer=sum(r["status"]=="no_tracer" for r in cases),
                          invalid_force=sum(r["status"]=="invalid_force" for r in cases))
            if any(n!=int(row[k]) for k,n in counts.items()):
                raise ValueError("Bad sample count")
            out = {k:row[k] for k in ident}
            out.update(counts)
            for tag, keep in (("q", lambda m:m=="qumond"), ("h", lambda m:m!="qumond"),
                              ("nfw", lambda m:m.startswith("nfw_")), ("dc14",lambda m:m.startswith("dc14_")),
                              ("empirical",lambda m:m=="empirical"), ("smooth",lambda m:m=="smooth")):
                sub = [r for r in valid if keep(r["model"])]
                out[tag] = min((float(r["p100"]) for r in sub), default=None)
                if tag in ("q","h"):
                    for k in ("gap","p025","p050","p100","p200","streaming_correct"):
                        value = min(float(r[k]) for r in sub)/(4096 if k=="streaming_correct" else 1)
                        if abs(value-float(row[tag+"_"+k]))>1.e-12:
                            raise ArithmeticError("Wrong summary")
            out["minimum"] = min(out["q"], out["h"])
            out["sigma90"] = max(0., min(float(r["gap"])/float(r["unit_noise"])
                                           for r in valid))/1.2815515655446004
            result.append(out)
    if groups:
        raise ValueError("Unmatched recovery trials")
    return result


def plot(rows, dest):
    plt.rcParams.update({"font.family":"STIXGeneral", "font.size":11, "mathtext.fontset":"stix",
                         "xtick.direction":"in", "ytick.direction":"in", "axes.linewidth":.75,
                         "pdf.fonttype":42})
    fig, axes = plt.subplots(1,2,figsize=(160/25.4, 3.1), sharey=True)
    fig.subplots_adjust(left=.097, right=.944, bottom=.18, top=.965, wspace=0.)
    for ax, gal, name in zip(axes, ("NGC7424","ESO300-014"), ("NGC 7424","ESO 300-G014")):
        ax.set(xlim=(-.16,4.18),ylim=(0,1.175), xticks=(0,1,2,3,4),
               yticks=(0,.2,.4,.6,.8,1.))
        ax.tick_params(top=True,right=True)
        ax.text(.05,.92,name,transform=ax.transAxes,color="#162f42",fontweight="bold",va="center")
        ax.axhline(.5,ls=(0,(3,3)),lw=.7,color="#798389")
        ax.grid(axis="y",lw=.45,color="#dce1e3")
        for family, color, marker, label in (("halo","#006a89","o","NFW and DC14"),
                                              ("joint","#ad421b","s","All controls")):
            sample = sorted((r for r in rows if r["galaxy"]==gal and r["control"]==family
                             and r["mode"]!="published"),key=lambda r:float(r["offset"]))
            x = [float(r["offset"]) for r in sample]
            y = [r["minimum"] for r in sample]
            if x!=[0,.25,.5,1.,2.,4.]:
                raise ValueError("Incomplete offset grid")
            for j in range(1,len(x)):
                complete = all(r["valid"]==r["total"] for r in sample[j-1:j+1])
                ax.plot(x[j-1:j+1], y[j-1:j+1], ls="-" if complete else ":", color=color,lw=1.3)
            for j,r in enumerate(sample):
                ax.plot(x[j], y[j],marker=marker, color=color,ms=5,
                        mfc=color if r["valid"]==r["total"] else "white",
                        label=label if j==0 else None)
    axes[0].set_ylabel("Minimum recovery probability")
    axes[1].tick_params(labelright=True, labelleft=False)
    axes[0].legend(frameon=False,loc="lower left",handlelength=1,handletextpad=.4)
    fig.text(.52,.036,"Extraction offset (arcsec)",ha="center")
    fig.savefig(dest,metadata={"CreationDate":None,"ModDate":None})


def run(root, out):
    rows = check(root)
    out.mkdir()
    with (out/"breakdown.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    plot(rows, out/"mhongoose_recovery.pdf")


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
