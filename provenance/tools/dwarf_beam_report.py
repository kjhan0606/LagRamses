"""Measure the sensitivity of dwarf acceleration contrasts to pressure and beam mixing."""
import csv
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


def read(name):
    with open(name + ".csv") as f:
        return list(csv.DictReader(f))


def reference(d):
    if d["mesh"] != "fine":
        return False
    if d["gal"] == "47":
        return float(d["inc"]) == 37.4 and float(d["ml"]) == 1
    return float(d["ml"]) == .5


def index(rows, response, az):
    keys = "gal task inc gas light ml mesh width sigma host law".split()
    sub = [d for d in rows if float(d["response"]) == response and int(d["azimuths"]) == az]
    out = {tuple(d[k] for k in keys): d for d in sub}
    assert len(out) == len(sub) == 512*7
    return out


laws = ["vq", "fire", "core_fixed"]
rows = read("contrasts")
assert len(rows) == 10752
assert all(int(d["valid"]) and int(d["correction_ok"]) and not int(d["invalid_pixels"]) for d in rows)
data, half, coarse = [index(rows, *args) for args in [(1, 256), (.5, 256), (1, 128)]]
assert data.keys() == half.keys() == coarse.keys()
response = read("response")
results = []
rep = {}
fields = ["circular", "beam", "intrinsic", "beam", "corrected"]
labels = ["Circular", "Beam only", "Pressure only", "Both", "Corrected"]
fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.45), sharey=True)
fig.subplots_adjust(wspace=0, left=.145, right=.988, top=.985, bottom=.15)
colors = ["#006da5", "#be480e", "#756398"]
for gal, ax in zip(["47", "133"], axes):
    base = [k for k in data if k[0] == gal]
    def delta(a, b, f, g):
        return max(abs(float(a[k][f])-float(b[k][g])) for k in base)
    stats = dict(azimuth=delta(data, coarse, "beam", "beam"),
                 half_beam=delta(data, half, "beam", "beam"),
                 pressure=delta(data, data, "intrinsic", "circular"),
                 mixing=delta(data, data, "beam", "intrinsic"),
                 residual=delta(data, data, "corrected", "circular"),
                 density_gradient=max(float(d["slope_test"+w]) for d in response if d["gal"] == gal for w in "12"),
                 width=max(abs(float(data[k]["beam"])-float(data[k[:7]+("2",)+k[8:]]["beam"]))
                           for k in base if k[7]=="1" and k[8]!="0"))
    rep[gal] = stats
    for row, (label, field) in enumerate(zip(labels, fields)):
        for subset in ["all", "reference"]:
            for sig in ([0] if row < 2 else [None, 6, 8, 10]):
                keys = [k for k in base if (int(k[8]) == sig if sig is not None else k[8] != "0")
                        and (subset == "all" or reference(data[k]))]
                ref = subset == "reference"
                expected = {"47": [16, 2], "133": [144, 16]}[gal][int(ref)] * (6 if sig is None else 1 if sig == 0 else 2)
                def val(k):
                    return float(data[k][field])
                q = [val(k) for k in keys if k[-1] == "vq"]
                assert len(q) == expected
                for j, law in enumerate(laws):
                    kk = [k for k in keys if k[-1] == law]
                    v = [val(k) for k in kk]
                    paired = [val(k[:-2]+("m11b", "vq"))-val(k) for k in kk]
                    assert len(v) == expected * (2 if gal == "47" and j else 1)
                    rec = dict(gal=gal, sample=subset, stage=label, sigma=sig if sig is not None else "6-10",
                               law=law, n=len(v), positive=sum(x>0 for x in v), low=min(v), high=max(v),
                               q_min_minus_max=min(q)-max(v), q_max_minus_min=max(q)-min(v),
                               paired_low=min(paired), paired_high=max(paired))
                    results.append(rec)
                    if sig in (None, 0):
                        y = 4-row+.22*(1-j)
                        assert min(v)>-.14 and max(v)<.18
                        ax.plot([min(v), max(v)], [y,y], color=colors[j], lw=4 if ref else 1.15,
                                solid_capstyle="round")
                        if ref:
                            ax.plot(np.median(v),y,marker=["o","s","D"][j],ms=4.8,
                                    mec="white",mew=.6,color=colors[j])
    ax.set(xlim=(-.14,.18), ylim=(-.6,5.68), yticks=range(5), yticklabels=labels[::-1],
           xticks=[-.1,-.05,0,.05,.1,.15], xlabel=r"$S$ (dex)")
    ax.tick_params(direction="in",top=True,right=True)
    ax.axvline(0, ls=":", lw=.9, color=".38", zorder=0, ymax=.82)
    ax.text(.04,.95,"DDO "+gal,transform=ax.transAxes,va="center",fontsize=10,weight="bold")
    for y in [.5,1.5,2.5,3.5]:
        ax.axhline(y, color=".90", lw=.55, zorder=0)
handles = [Line2D([],[],color=color,lw=2,marker=m,ms=4) for color,m in zip(colors,"osD")]
axes[0].legend(handles, ["QUMOND","FIRE-2","Burkert"],loc="upper center", ncol=3, fontsize=10,
               bbox_to_anchor=(.5,.91), frameon=False, handlelength=1.25, handletextpad=.4, columnspacing=1)
axes[1].legend([Line2D([],[],color=".3",lw=w) for w in (1.15,4)],["Full range","Reference range"],
               loc="upper center", bbox_to_anchor=(.5,.91), ncol=2, frameon=False, fontsize=10)
fig.savefig("contrast.png",dpi=165)
fig.savefig("contrast.pdf")
with open("ranges.csv", "x") as f:
    w = csv.DictWriter(f,list(results[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(results)
print(json.dumps(rep,allow_nan=False,indent=2))
