"""Plot marginal intervals from Grammar 1751382, with no refitting."""
import csv
import hashlib
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

path = Path(__file__).resolve().parents[1]/"results/ddo154_aniso_1751382/envelopes.csv"
if hashlib.sha256(path.read_bytes()).hexdigest() != "332a076bc8b6741da8bc2a8283f724df59fbc6ab163bc1f587b67fb41b79c915":
    raise ValueError("Unexpected DDO 154 intervals")
with path.open() as stream:
    entries = list(csv.DictReader(stream))

ink = "#222e3f"
plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix",
                     "font.size": 11, "axes.labelcolor": ink, "text.color": ink,
                     "xtick.direction": "in", "ytick.direction": "in", "axes.linewidth": .7,
                     "pdf.fonttype": 42})
fig, ax = plt.subplots(figsize=(160/25.4, 3.15))
fig.subplots_adjust(left=.093, right=.976, bottom=.171, top=.967)
ax.set(xlim=(45, 375), ylim=(0., 4.73), xticks=range(60, 361, 30),
       xlabel="Angular radius (arcsec)", ylabel=r"$\sigma_R/\sigma_z$")
ax.tick_params(top=True, right=True)
ax.axhline(1., color="#444c56", ls=(0, (4, 3)), lw=.85, zorder=0)
for theta in (120, 270):
    ax.axvspan(theta-6., theta+6., color="#e9edf2", lw=0, zorder=-1)
legend = []
for height, color, marker in ((.20, "#155b92", "o"), (.65, "#b74c12", "s")):
    rows = [r for r in entries if float(r["height_kpc"]) == height]
    x = [float(r["angle_arcsec"]) for r in rows]
    if x != list(range(60, 361, 15)):
        raise ValueError("Unexpected angular sampling")
    lo, hi = ([float(r[key]) for r in rows] for key in ("min_sigma_ratio", "max_sigma_ratio"))
    ax.vlines(x, lo, hi, color=color, lw=1.3)
    for edge in (lo, hi):
        ax.plot(x, edge, marker, color=color, ms=3.5, mew=0)
    legend.append(Line2D([], [], color=color, lw=1.3, marker=marker, ms=4,
                         label=fr"$h={height:.2f}$ kpc"))
legend.append(Line2D([], [], color="#444c56", lw=.85, ls="--", label="Isotropy"))
ax.text(.027, .925, "DDO 154", transform=ax.transAxes, fontweight="bold")
ax.legend(handles=legend, frameon=False, loc="upper left", bbox_to_anchor=(.015, .90),
          borderaxespad=0, handlelength=1.7, handletextpad=.55, labelspacing=.25)
fig.savefig(sys.argv[1], metadata={"CreationDate": None, "ModDate": None})
