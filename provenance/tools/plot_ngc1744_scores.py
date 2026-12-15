"""Display the 24 frozen scores for each NGC 1744 prediction."""
from pathlib import Path
import hashlib
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

source = Path(__file__).resolve().parents[1]/"results/ngc1744_sky_1751511/products/los_empirical.json"
if hashlib.sha256(source.read_bytes()).hexdigest() != "caa726df9bd8810dcd6a47c9aab50b373ffde3a6b050c9064d23195bc02785d8":
    raise ValueError("Expected Grammar 1751511 predictions")
data = json.loads(source.read_text())["full"]
plt.rcParams.update({"font.family":"STIXGeneral", "font.size":11, "mathtext.fontset":"stix",
                     "xtick.direction":"in", "ytick.direction":"in", "axes.linewidth":.7, "pdf.fonttype":42})
fig, axes = plt.subplots(2, 1, figsize=(160/25.4, 3.7), sharex=True)
fig.subplots_adjust(left=.188, right=.976, bottom=.146, top=.979, hspace=0.)
labels = ("NFW", "Empirical RAR", "QUMOND")
for ax, key, label in zip(axes, ("resolved", "circular"), ("Resolved stars", "Azimuthal mean")):
    info = data[key]
    rows = info["rows"]
    cut = info["threshold_kms"]
    if len({r["scenario"] for r in rows}) != 24:
        raise ValueError("Incomplete scenarios")
    ax.set(ylim=(-.55, 3.15), xlim=(0., .85), yticks=range(3), yticklabels=labels)
    ax.tick_params(top=True, right=True)
    ax.axvline(cut, color="#3d4755", lw=.9, ls=(0, (4, 3)))
    ax.text(.025, .85, label, transform=ax.transAxes, color="#223147", fontweight="bold")
    ax.text(cut+.018, 2.73, "Threshold", va="center", color="#3d4755")
    for j, (field, color, mark) in enumerate(zip(("nfw_kms", "oriented_kms", "qumond_kms"),
                                               ("#ad421b", "#735399", "#006a89"), ("s","D","o"))):
        # Keep a common vertical ordering for the same map across all rows.
        x = [row[field] for row in rows]
        if not all(0 < v < .85 for v in x):
            raise ValueError("Score outside the displayed range")
        ax.scatter(x, [j+(i-11.5)*.023 for i in range(24)], marker=mark, s=12,
                   c=color, alpha=.84, linewidths=.28, edgecolors="white")
axes[-1].set_xlabel(r"Velocity score (km s$^{-1}$)")
fig.savefig(sys.argv[1], metadata={"CreationDate":None, "ModDate":None})
