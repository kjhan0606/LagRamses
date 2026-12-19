"""Plot the effect of exchanging distant gas at fixed local baryonic gravity."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

with open("exterior.csv") as stream:
    ext = list(csv.DictReader(stream))
with open("exchange.csv") as stream:
    base = {(r["site"], float(r["sigma_cells"]), int(r["radius_cells"])): r for r in csv.DictReader(stream)}
assert len(ext) == 96 and len(base) == 72
for row in ext:
    ref = base[row["site"],float(row["sigma_cells"]),int(row["radius_cells"])]
    name = row["inner"]
    for k, reference in (("gas", "gas_"+name), ("original_gap", "fixed_"+name), ("cdm", "cdm")):
        np.testing.assert_allclose(float(row[k]), float(ref[reference]), rtol=1.e-10, atol=1.e-25)

plt.rcParams.update({"font.size":10, "font.family":"serif", "mathtext.fontset":"stix",
                     "pdf.fonttype":42, "xtick.direction":"in", "ytick.direction":"in"})
fig, axes = plt.subplots(2,2,figsize=(7.25,5.4),sharex=True,sharey=True)
fig.subplots_adjust(left=.108,right=.989,top=.984,bottom=.112,hspace=0,wspace=0)
radii = [2,4,6,8]
widths = [1.,1.5,2.]
styles = [(28,"original_gap","Original","#243654","o","-"),
          (28,"exchanged_gap","Beyond 28 cells","#be4a20","s","--"),
          (44,"exchanged_gap","Beyond 44 cells","#008376","^",":")]
summary = []
for i, site in enumerate(("l_PP","q_PP")):
    x = np.array([float(base[site,1.5,r]["radius_kpc"]) for r in radii])
    for j, (model, label) in enumerate((("l",r"$\Lambda$CDM gas"), ("q","QUMOND gas"))):
        ax = axes[i,j]
        ax.axhline(0,color=".48",lw=.7,zorder=0)
        for cut, key, name, color, marker, style in styles:
            data = {(float(r["sigma_cells"]),int(r["radius_cells"])):float(r[key])*1.e12 for r in ext
                    if r["site"]==site and r["inner"]==model and int(r["cut_cells"])==cut}
            y = np.array([[data[s,r] for r in radii] for s in widths])
            if key == "original_gap":
                ax.fill_between(x, y.min(axis=0), y.max(axis=0),color=color, alpha=.105,lw=0)
                original = y
            else:
                changes = original*y < 0
                summary.append(dict(site=site, gas=model, cut=cut,
                                    reversals=[r for r,yes in zip(radii,changes.all(axis=0)) if yes],
                                    flips=changes.sum(axis=1).tolist()))
            ax.plot(x, y[1], color=color, marker=marker, ms=5, lw=1.25, ls=style,
                    label=name, mfc="white" if key!="original_gap" else color)
        ax.text(.045,.942,site+"   "+label, transform=ax.transAxes,va="top",fontsize=10)
        ax.set_xticks([25,50,75])
        ax.tick_params(top=True,right=True)
        ax.set_xlim(17,99)
        ax.grid(axis="y",alpha=.14)
lo = min(a.dataLim.ymin for a in axes.flat)
hi = max(a.dataLim.ymax for a in axes.flat)
axes[0,0].set_ylim(lo-.06*(hi-lo),hi+.23*(hi-lo))
axes[1,0].legend(loc="lower left",frameon=False,fontsize=10,handlelength=2,borderaxespad=.3,labelspacing=.25)
fig.text(.554,.024,"Proper radius (kpc)",ha="center")
fig.text(.018,.55,r"$g_{\rm QUMOND} - (g_{\rm gas}+g_{\rm CDM})$  ($10^{-12}$ m s$^{-2}$)",va="center",rotation=90)
fig.savefig("comparison.pdf")
fig.savefig("comparison.png",dpi=175)
Path("changes.json").write_text(json.dumps(summary,indent=2)+"\n")
