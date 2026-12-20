"""Show the joint error distribution over paired draws for the fixed models."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

with open("joint.csv") as f:
    table = list(csv.DictReader(f))
haloes = ("m11i", "m11e", "m11h", "m11d", "m11b", "NFW")
fig, axes = plt.subplots(1, 2, figsize=(8.1, 4.25), sharex=True, sharey=True,
                         gridspec_kw={"wspace": 0})
for ax, metric, title in zip(axes, ("fixed", "shape"), ("Fixed velocities", "One velocity scale")):
    for case, field, offset, color, symbol, label in [
        ("fine", "raw" if metric=="fixed" else "raw_shape", .2, "#903e22", "s", "No beam"),
        ("fine", metric, 0, "#005981", "o", "30 arcsec"),
        ("half_beam", metric, -.2, "#248166", "^", "15 arcsec")]:
        points = []
        for halo in haloes:
            r, = [t for t in table if t["prior"]=="constant_sfr_broad" and t["halo"]==halo
                  and t["selection"]=="aperture" and t["rings"]=="3" and t["case"]==case]
            assert int(r["n"])==4096
            points.append([100*float(r[field+p]) for p in ("16","50","84")])
        lo, mid, hi = np.array(points).T
        ax.errorbar(mid, np.arange(5,-1,-1)+offset, xerr=[mid-lo,hi-mid],
                    fmt=symbol, color=color, ms=4, capsize=2, lw=1, label=label)
    ax.axvline(5, ymin=.105, ymax=.885, color=".55", ls=":", lw=.9, zorder=0)
    ax.set_yticks(range(6), haloes[::-1])
    ax.set_ylim(-1.45,6.22)
    ax.set_xlim(-1, 95)
    ax.set_xticks([0, 20, 40, 60, 80])
    ax.text(.04,.955,title,va="top",transform=ax.transAxes,fontsize=11)
    ax.tick_params(direction="in", top=True)
axes[0].legend(loc="lower center", ncol=3, frameon=False, fontsize=9,
               columnspacing=.45, handletextpad=.12, handlelength=1.5)
fig.supxlabel("Largest fractional velocity difference at three offsets (%)",fontsize=11)
fig.subplots_adjust(left=.095,right=.988,top=.984,bottom=.15)
for suffix in ("pdf","png"):
    fig.savefig("joint."+suffix, dpi=155)

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.05), sharex=True, sharey=True,
                         gridspec_kw={"wspace": 0})
for ax, metric, title in zip(axes, ("fixed", "shape"), ("Fixed velocities", "One velocity scale")):
    for rings, offset, color, symbol, label in [("3", .115, "#005981", "o", "All three"),
                                                 ("2", -.115, "#963d1c", "s", "Outer two")]:
        points = []
        for halo in ("m11i", "m11e", "NFW"):
            selection = "aperture" if halo == "NFW" else "mass_window"
            r, = [t for t in table if t["prior"]=="constant_sfr_broad" and t["halo"]==halo
                  and t["selection"]==selection and t["rings"]==rings and t["case"]=="fine"]
            points.append([100*float(r[metric+p]) for p in ("16","50","84")])
        lo, mid, hi = np.array(points).T
        ax.errorbar(mid, np.arange(2,-1,-1)+offset, xerr=[mid-lo,hi-mid], fmt=symbol,
                    color=color, ms=5, capsize=2, lw=1, label=label)
    ax.axvline(5, ymin=.16, ymax=.85, color=".5", ls=":", lw=1, zorder=0)
    ax.set_yticks(range(3), ["NFW", "m11e", "m11i"])
    ax.set_ylim(-.93,2.88)
    ax.set_xlim(0,42)
    ax.set_xticks([5,15,25,35])
    ax.text(.05,.94,title,va="top",transform=ax.transAxes,fontsize=11)
    ax.tick_params(direction="in", top=True)
axes[0].legend(loc="lower center", ncol=2, frameon=False, fontsize=10,
               columnspacing=1, handletextpad=.3, handlelength=1.6)
fig.supxlabel("Largest fractional velocity difference (%)",fontsize=11)
fig.subplots_adjust(left=.10,right=.988,top=.98,bottom=.19)
for suffix in ("pdf","png"):
    fig.savefig("offsets."+suffix, dpi=155)
