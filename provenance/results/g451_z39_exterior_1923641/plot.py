"""Plot the paired G451 force tables. Positive acceleration points inward."""

from pathlib import Path
import csv

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MaxNLocator

here = Path(__file__).resolve().parent
mpl.rcParams.update({"font.size": 10, "axes.labelsize": 11, "axes.titlesize": 10,
                     "pdf.fonttype": 42, "mathtext.fontset": "dejavusans",
                     "xtick.labelsize": 9, "ytick.labelsize": 9, "axes.linewidth": .85,
                     "legend.fontsize": 10, "text.color": "#172936",
                     "axes.edgecolor": "#243843", "axes.labelcolor": "#172936",
                     "xtick.color": "#243843", "ytick.color": "#243843"})
rows = list(csv.DictReader((here / "paired.csv").open()))
fig, axes = plt.subplots(2, 2, sharex=True, sharey="row", figsize=(7.6, 5.9))
fig.subplots_adjust(left=.118, right=.988, bottom=.115, top=.986, wspace=0, hspace=0)
blue, orange, gray = "#176596", "#bd481b", "#52676a"
labels = [(r"$z=48.98$", "native49", blue, "o", "-"),
          (r"$z=39$, earlier frame", "native39_at_old_frame", gray, "D", "--"),
          (r"$z=39$, current frame", "native39", orange, "s", "-")]
for col, (site, title) in enumerate([("tag", "Peak in tracer-majority gas"),
                                     ("full", "Peak in the registered region")]):
    top, low = axes[:, col]
    region = [r for r in rows if r["site"] == site]
    fine = [r for r in region if r["cells_per_side"] == "512"]
    x = [int(r["radius_kpc"]) for r in fine]
    assert x == [8, 12, 16]
    for label, key, color, marker, style in labels:
        top.plot(x, [float(r[key])*1.e13 for r in fine], label=label, marker=marker,
                 color=color, ls=style, lw=1.5, ms=5, mfc="none" if marker=="D" else color,
                 zorder=6 if marker=="D" else 4)
    top.text(.04, .945, title, transform=top.transAxes, va="top", fontweight="bold")
    top.axhline(0, lw=.75, color="#8f9da3", ls=":")
    for tag, epoch, color, marker in (("49", "48.98", blue, "o"), ("39", "39", orange, "s")):
        for n in ("256", "512"):
            fine_grid = n == "512"
            y = [float(r["residual_pct"+tag]) for r in region if r["cells_per_side"] == n]
            low.plot(x, y, label=rf"$z={epoch}$, $ {n}^3$", color=color,
                     lw=1.5 if fine_grid else 1, marker=marker, ms=4.2 if fine_grid else 7,
                     mfc=color if fine_grid else "white", ls="-" if fine_grid else "--")
    low.set_xlabel(r"Proper radius $R$ (kpc)")
    for ax in top, low:
        ax.set_xlim(7.1, 16.9)
        ax.set_xticks(x)
        ax.xaxis.set_minor_locator(AutoMinorLocator(4))
        ax.yaxis.set_major_locator(MaxNLocator(6, prune="both"))
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        ax.tick_params(which="both", direction="in", top=True, right=True, length=3)
        ax.tick_params(which="minor", length=1.8)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e6eaec", lw=.6)
axes[0,0].set_ylabel(r"$g_{\rm in}^{\rm AMR}$ ($10^{-13}$ m s$^{-2}$)")
axes[1,0].set_ylabel(r"Rms error in nonlinear term (%)")
axes[0,0].set_ylim(-4.55, 3.05)
axes[0,0].set_yticks([-4, -3, -2, -1, 0, 1, 2])
axes[1,0].text(.04, .935, "Uniform exterior field", transform=axes[1,0].transAxes,
               va="top", fontweight="bold")
axes[1,0].set_ylim(0, axes[1,0].get_ylim()[1]*1.38)
axes[0,0].legend(frameon=False, loc="upper left", bbox_to_anchor=(.01,.865), labelspacing=.23)
axes[1,1].legend(frameon=False, loc="upper left", bbox_to_anchor=(.01,.985), labelspacing=.3)
fig.savefig(here / "exterior.pdf", metadata={"Title": "G451 | QUMOND radial acceleration and the uniform exterior field approximation",
                                             "CreationDate": None, "ModDate": None})
