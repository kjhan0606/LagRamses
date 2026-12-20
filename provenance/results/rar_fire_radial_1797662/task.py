"""Plot median recovery of injected circular rotation fields in the fixed outer annulus."""
import csv
import numpy as np
from scipy.special import ndtr, ndtri
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

with open("coverage.csv") as f:
    rows = list(csv.DictReader(f))
with open("regions.csv") as f:
    wide = list(csv.DictReader(f))
assert len(wide) == 768 and len(rows) == 1152


def estimates(host, beam, tilt, kind, grid=512):
    data = wide if kind == "full" else rows
    selected = [r for r in data if r["host"] == host and int(r["beam"]) == beam
                and int(r["tilt"]) == tilt and int(r["n"]) == grid]
    if kind == "full":
        sample = [r for r in selected if r["fit"] == "all"]
        key = "gap100"
    else:
        sample = [r for r in selected if int(r["rings"]) == (4 if kind == "four" else 12)]
        key = "known_gap" if kind == "known" else "fit_gap"
    assert sorted(int(r["angle"]) for r in sample) == list(range(0, 360, 45))
    gap = np.array([float(r[key]) for r in sample])
    assert gap.min() > 0
    rate = ndtr(gap/2)
    target = 200*ndtri(.9)/gap
    np.testing.assert_allclose(ndtr(gap*target/200), .9)
    return np.median(rate)*100, np.median(target)


plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans", "pdf.fonttype": 42,
                     "axes.spines.top": True, "axes.linewidth": .65, "xtick.direction": "in"})
hosts = ["m11b", "m11q", "m11c", "m11v"]
kinds = ["full", "four", "twelve", "known"]
styles = zip(kinds, ["All radii, 4 rings", "Local, 4 rings", "Local, 12 rings", "Local, 12 rings, neighbours known"],
             ["#ae4e0a", "#117465", "#154b91", "#6c5284"], ["D", "s", "o", "^"])
styles = list(styles)
fig, axes = plt.subplots(1, 2, figsize=(7.7, 4.75), sharex=True, sharey=True)
fig.subplots_adjust(left=.152, right=.983, bottom=.135, top=.985, wspace=0)
records = []
for beam, ax in enumerate(axes, 1):
    ax.set_xlim(47, 103)
    ax.set_ylim(-.63, 9.95)
    ax.set_xticks(range(50, 101, 10))
    ax.set_yticks(range(8), [h+"   "+t for h in hosts[::-1] for t in ("free", "fixed")])
    ax.tick_params(axis="y", length=0, pad=5)
    ax.grid(axis="x", color="#d3dce2", lw=.55, zorder=0)
    ax.axvline(50, c="#6f787f", ls="--", lw=.85)
    for j in (0, 2):
        ax.axhspan(2*j-.5, 2*j+1.5, color="#edf3f8", zorder=-1)
    ax.text(.5, .965, f"Beam FWHM  {beam} kpc", ha="center", va="top", transform=ax.transAxes, weight="bold")
    for i, (kind, label, color, marker) in enumerate(styles):
        xs, ys = [], []
        for k, host in enumerate(hosts):
            for tilt in (0, 1):
                x, snr = estimates(host, beam, tilt, kind)
                other = [estimates(host, beam, tilt, kind, grid)[0] for grid in (256,384)]
                records.append(dict(host=host, beam=beam, tilt=tilt, kind=kind, median_pct=x,
                                    median_snr90=snr, min_pct=min(other+[x]), max_pct=max(other+[x])))
                xs.append(x)
                ys.append(7-2*k-tilt+(.22-i*.148))
        ax.scatter(xs, ys, c=color, marker=marker, s=22, edgecolors="white", lw=.36, zorder=3, label=label)
    h, labels = ax.get_legend_handles_labels()
    sl = slice(0, 2) if beam == 1 else slice(2, 4)
    ax.legend(h[sl], labels[sl], frameon=False, loc="upper center", bbox_to_anchor=(.5,.927),
              handletextpad=.28, borderaxespad=0, handlelength=1.1, labelspacing=.25)
fig.supxlabel("Correct classification of circular models (%)", x=.565, y=.014, fontsize=10)
fig.savefig("radial.pdf")
fig.savefig("radial.png", dpi=165)
with open("forecast.csv", "w") as f:
    writer = csv.DictWriter(f, fieldnames=records[0])
    writer.writeheader()
    writer.writerows(records)
print("FIRE_RADIAL_VERIFIED")
