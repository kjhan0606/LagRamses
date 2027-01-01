"""Plot only the verified, precomputed G451 changes from changes.csv."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

here = Path(__file__).resolve().parent
with (here/"changes.csv").open() as f:
    table = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
series = [r for r in table if r["azimuths"] == 256]
x = [r["radius_kpc"] for r in series]
mpl.rcParams.update({"font.size": 10, "pdf.fonttype": 42, "axes.edgecolor": "#263541",
                     "legend.fontsize": 10, "text.color": "#112b3d", "mathtext.fontset": "dejavusans"})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.65, 3.74), sharex=True, sharey=True)
fig.subplots_adjust(left=.112, bottom=.153, right=.989, top=.982, wspace=0)
for ax, title in zip((a, b), ("Change from $z=48.98$ to $39$", "Change of geometry at $z=39$")):
    ax.set(xlim=(7, 17), ylim=(-39, 30), xlabel=r"Proper radius $R$ (kpc)")
    ax.set_xticks(x)
    ax.set_yticks(range(-30, 21, 10))
    ax.tick_params(which="both", labelsize=9, direction="in", top=True, right=True)
    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.grid(axis="y", lw=.5, color="#e5eaed")
    ax.axhline(0, color="#778894", lw=.85)
    ax.text(.045, .953, title, transform=ax.transAxes, va="top", weight="bold")
a.set_ylabel("Change in outward acceleration (%)")
for ax, column, title, color, mark in (
        (a, "fixed", "Earlier centre and axis", "#176596", "o"),
        (a, "total", "Reselected centre and axis", "#be4919", "s"),
        (b, "centre", "Centre", "#0a7567", "o"),
        (b, "axis", "Axis", "#784b92", "s")):
    values = [r[column] for r in series]
    ax.plot(x, values, label=title, color=color, lw=1.55, marker=mark, ms=5, zorder=4)
    for r in series:
        radius = r["radius_kpc"]
        if ax is a:
            samples = [row[column] for row in table if row["radius_kpc"] == radius and row["azimuths"] == 64]
        else:
            samples = [r[k] for k in r if k.startswith(column+"_at_")]
        xbar = radius + ({"centre": -.13, "axis": .13}.get(column, 0.))
        ax.vlines(xbar, min(samples), max(samples), lw=1.25, color=color)
        ax.plot([xbar, xbar], [min(samples), max(samples)], marker="_", ms=7, ls="none", color=color)
for ax in a, b:
    ax.legend(frameon=True, facecolor="white", framealpha=1, edgecolor="none",
              loc="upper left", bbox_to_anchor=(.025, .874), borderpad=.23, labelspacing=.28)
a.text(.043, .045, "Bars span four sets of 64 azimuths", transform=a.transAxes, fontsize=9)
b.text(.043, .045, "Bars span both orders of substitution", transform=b.transAxes, fontsize=9)
fig.savefig(here/"geometry.pdf", metadata={"Title": "G451 | QUMOND before stellar birth",
                                          "CreationDate": None, "ModDate": None})
