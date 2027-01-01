"""Show the number of distinct SPARC galaxies per aperture and interval."""
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator
from matplotlib.patches import Rectangle

mpl.rcParams.update({"font.size":10, "font.family":"DejaVu Sans",
                     "mathtext.fontset":"dejavusans", "pdf.fonttype":42,
                     "axes.labelsize":11, "axes.linewidth":.8,
                     "xtick.direction":"in", "ytick.direction":"in"})
ink = "#142c43"
blue = "#155e79"
orange = "#b85427"
palette = LinearSegmentedColormap.from_list("ocean", ["#f7fafc","#b5dedf","#348997","#0b3956"])
grid = json.loads(Path("reference.json").read_text())["intervals"]
counts = json.loads(Path("coverage.json").read_text())
radii = [4., 8., 12., 16., 20.87]
edges = [r["log_gbar"][0] for r in grid]+[grid[-1]["log_gbar"][-1]]
peak = max(r["galaxies"] for r in counts)
fig, (a,b) = plt.subplots(2,1, figsize=(7.4,4.95), sharex=True,
                          gridspec_kw=dict(hspace=0, height_ratios=[1.05,1]))
fig.subplots_adjust(bottom=.132, top=.975, left=.119, right=.951)
a.set_ylim(0,6.2)
a.set_xlim(edges[0], edges[-1])
a.set_yticks([j+.5 for j in range(len(radii))], [f"{r:g}" for r in radii])
a.set_ylabel(r"$R_{\rm max}$ (kpc)")
a.text(.02,.90,"SPARC galaxies per interval",
       color=ink, weight="bold", transform=a.transAxes, va="center")
for r in counts:
    i = radii.index(r["radius_kpc"])
    x, mid, y = r["log_gbar"]
    val = r["galaxies"]
    c = palette(val/peak)
    a.add_patch(Rectangle((x,i), y-x, 1, facecolor=c, edgecolor="white", lw=.9))
    a.text(mid,i+.5,str(val),color=ink if c[1]>.61 else "white",ha="center",va="center")
    if "NGC2403" in r["added"]:
        a.add_patch(Rectangle((x+.008, i+.06), y-x-.016, .88, edgecolor="white", fill=False, lw=2.8))
        a.add_patch(Rectangle((x+.008, i+.06), y-x-.016, .88, edgecolor=orange, fill=False, lw=1.5))
a.legend(handles=[Rectangle((0,0),1,1, fill=False, edgecolor=orange, lw=1.5,
                            label="First aperture including NGC 2403")],
         loc="center right", bbox_to_anchor=(.996,.90), frameon=False,
         handlelength=1.2, handletextpad=.6, fontsize=10)
b.axhline(0., ls=(0,(4,3)), lw=.85,color="#60758a", zorder=0)
for x in edges[1:-1]:
    b.axvline(x, color="#dce6ee", lw=.55, zorder=-1)
# Input percentiles are precomputed for the midpoint of each 0.25 dex interval.
for i,row in enumerate(grid):
    if not row["strict"]["galaxies"]:
        continue
    x = row["log_gbar"][1]
    q16,median,q84 = [v[1] for v in row["strict"]["residual_dex"]]
    b.plot([x,x],[q16,q84],lw=2.2,solid_capstyle="round",color=blue)
    b.scatter(x,median, s=43, color=orange, zorder=4, ec="white", lw=.8)
b.set_ylabel(r"$\log_{10}(g_{\rm obs}/g_{\rm RAR})$ (dex)")
b.set_xlabel(r"$\log_{10}[g_{\rm bar}/(\mathrm{m\,s}^{-2})]$")
b.set_xticks(edges)
b.xaxis.set_minor_locator(MultipleLocator(.125))
b.yaxis.set_major_locator(MultipleLocator(.1))
b.yaxis.set_minor_locator(MultipleLocator(.05))
b.set_ylim(-.265,.315)
b.text(.02,.90,r"$R_{\rm max}=20.87$ kpc",transform=b.transAxes, color=ink,va="center")
b.scatter([],[],s=38,color=orange,label="Median")
b.plot([],[],lw=2.2,color=blue,label="16th to 84th percentiles")
b.legend(loc="upper right", frameon=True, facecolor="white", framealpha=.95, edgecolor="none",
         ncol=2, columnspacing=1.3, handlelength=1.4, fontsize=10, handletextpad=.55,
         borderaxespad=.35)
for ax in (a,b):
    ax.tick_params(right=True, which="both", labelsize=9)
    ax.set_axisbelow(False)
a.tick_params(axis="x", top=True, which="both")
b.tick_params(axis="x", top=True, which="both")
fig.savefig("sparc_apertures.pdf", metadata={"CreationDate":None, "ModDate":None})
