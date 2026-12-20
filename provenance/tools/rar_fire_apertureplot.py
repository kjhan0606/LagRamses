"""Plot intrinsic force profiles and projected outer acceleration differences."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(name):
    with open(name + ".csv") as f:
        return list(csv.DictReader(f))


plt.rcParams.update({"font.size":10, "pdf.fonttype":42, "axes.linewidth":.8})
fig, (left, right) = plt.subplots(1, 2, figsize=(8.6, 3.95), sharey=True)
fig.subplots_adjust(left=.103, bottom=.16, top=.985, right=.981, wspace=0.)
blue, orange, green = "#225891", "#b54d16", "#007758"
rows = read("refine")
selected = [r for r in rows if int(r["cut"]) == 114 and 7.5 <= float(r["radius"]) <= 10.5]
r = np.array([float(t["radius"]) for t in selected])
for k, label, color, style in [("total", "Total", blue, "-"), ("Q", "QUMOND", orange, "-"),
                               ("scalar", "Scalar", ".27", "--"), ("vector", "Local vector", "#7650a0", ":")]:
    g = np.array([float(t[k]) for t in selected])
    left.plot(r, np.log10(g/g[r == 7.75][0]), style, lw=1.9, color=color, label=label)
left.set(xlim=(7.45,10.55), xticks=[7.75,8.25,8.75,9.25,9.75,10.25],
         ylabel=r"$\log_{10}(g/g_{\rm ref})$", xlabel="Radius (kpc)")
left.legend(loc="upper left", frameon=False, ncol=2, columnspacing=1.2, handlelength=2., fontsize=10)
left.text(.055, .06, "m11b", transform=left.transAxes, fontsize=10, weight="bold")
outer_pairs = [(7.75,9.75),(7.75,10.25),(8.25,10.25)]
table = read("summary")
for j, (a,b) in enumerate(outer_pairs):
    subset = [t for t in table if (float(t["a"]), float(t["b"])) == (a,b)]
    assert len(subset) == 12
    primary, = [t for t in subset if int(t["cut"]) == 114 and int(t["n"]) == 640 and int(t["box"]) == 256]
    for dx,k,color,symbol,label in [(-.21,"total",blue,"s","Total"),(0.,"gas",green,"o","Gas"),(.21,"Q",orange,"^","QUMOND")]:
        low, high = min(float(t[k+"_min"]) for t in subset), max(float(t[k+"_max"]) for t in subset)
        right.vlines(j+dx, low, high, lw=1.5, color=color)
        right.plot(j+dx, float(primary[k]), symbol, color=color, ms=5., label=label if j == 0 else None)
right.set(xticks=range(3), xticklabels=[f"{a:.2f}–{b:.2f}" for a,b in outer_pairs],
          xlim=(-.52,2.52), xlabel="Inner and outer radii (kpc)")
right.legend(loc="upper center", ncol=3, columnspacing=1., handlelength=1., handletextpad=.25,
             fontsize=10, frameon=False)
for ax in (left, right):
    ax.set_ylim(-.145,.112)
    ax.axhline(0., color=".6", lw=.7, zorder=-1)
    ax.grid(axis="y", color=".92", lw=.6)
    ax.set_axisbelow(True)
    ax.tick_params(direction="in", top=True, right=True)
fig.savefig("aperture.pdf")
fig.savefig("aperture.png", dpi=160)
print("FIRE_EDGE_PLOT_VERIFIED")
