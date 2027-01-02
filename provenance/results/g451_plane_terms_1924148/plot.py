"""Render the audited table of sign reversals. Pass the directory containing fractions.csv."""
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

CASES = [
    ("models", "Full models"),
    ("remove_cdm", "Remove CDM"),
    ("law_l", r"Change law, $\Lambda$CDM gas"),
    ("law_q", "Change law, QUMOND gas"),
    ("gas_newton", "Change gas, Newtonian"),
    ("gas_qumond", "Change gas, QUMOND"),
]
COLOUR = LinearSegmentedColormap.from_list("weight", ["#f5f9fa", "#aedacf", "#449291", "#164568"])
INK = "#142e43"
plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42, "mathtext.fontset": "dejavusans",
                     "axes.edgecolor": "#738896", "text.color": INK})


def draw(root):
    with (root/"fractions.csv").open() as stream:
        data = {(r["stage"], r["centre"], int(r["radius_kpc"])): r for r in csv.DictReader(stream)
                if r["normals"] == "576"}
    assert len(data) == 12
    fig, axes = plt.subplots(2, 2, figsize=(7.18, 5.04))
    fig.subplots_adjust(left=.313, right=.992, bottom=.079, top=.925, hspace=0, wspace=0)
    fig.text(.5, .957, "Solid angle with opposite radial peculiar accelerations (%)",
             ha="center", va="center", weight="bold")
    for i, (centre, name) in enumerate([("l", r"$\Lambda$CDM"), ("q", "QUMOND")]):
        for j, (stage, z) in enumerate([("step621", "48.98"), ("z39", "39")]):
            ax = axes[i, j]
            ax.set(xlim=(0, 3), ylim=(6, -1.26), xticks=[], yticks=[])
            ax.text(1.5, -.91, name + r" peak, $z=" + z + "$", ha="center", va="center")
            for k, radius in enumerate((8, 12, 16)):
                ax.text(k+.5, -.31, str(radius), ha="center", va="center")
                row = data[stage, centre, radius]
                for y, (key, label) in enumerate(CASES):
                    f = float(row[key])
                    assert 0 <= f <= 1
                    ax.add_patch(Rectangle((k, y), 1, 1, facecolor=COLOUR(f), edgecolor="white", lw=1))
                    value = f"{f*100:.1f}" if 0 < f < 1 else str(int(f*100))
                    if 0 < f < .0005:
                        value = "<0.1"
                    if .9995 < f < 1:
                        value = ">99.9"
                    ax.text(k+.5, y+.5, value, ha="center", va="center",
                            color="white" if f > .64 else INK)
                    if k == j == 0:
                        ax.text(-.085, y+.5, label, ha="right", va="center", fontsize=9.5)
            for y in (0, 2, 4):
                ax.axhline(y, color="#92aeb8", lw=.6)
    fig.text(.652, .03, r"$R$ (proper kpc)", ha="center", va="center")
    fig.savefig(root/"g451_signs.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(root/"g451_signs.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
