"""Display the six stored G451 outputs. No snapshot files are read."""
from hashlib import sha256
import csv
import json
import math
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

root = Path(__file__).resolve().parent


def archive(name, digest):
    raw = (root.parent/name).read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def history():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    dynamics = archive("g451_mode_forces_1884696/mode_forces.json",
                       "8abf7d668f16bcb53b94b51cb0496fdeae6a273c738d29e4136c9d42bb6849cd")
    sites = archive("g451_expansion_1884603/expansion.json",
                    "f0066464c8f97129c47e208ea493d4f29957f7701e8ced2e82292ef795f4590c")
    measured = archive("g451_pair_update_1923299/measurements.json",
                       "641009a37d3e2bbc9db00d9771fcf4507cb56884076f22d0b41cf24b097cb345")["fixed_sites"]
    assert measured["centres"] == sites["centres"]
    updated = None
    if (root/"flow.json").exists():
        updated = json.loads((root/"flow.json").read_text())["epochs"]
    result = []
    for location, pos in sites["centres"].items():
        for radius in (2, 4):
            key = f"{location}_{radius}"
            for stage in ("epoch", "resume", "extend", "step621"):
                d = dynamics[stage]
                force = d["sites"][key]
                gas = sites["epochs"][stage]["q"]
                assert d["aexp"] == gas["aexp"]
                other = gas["sites"][key]
                assert math.isclose(force["D"], other["proper_over_H"], abs_tol=1.e-11)
                result.append((location, radius, d["redshift"], other["mean_over_cosmic"],
                               force["D"], force["native"]["inward"]))
            earlier = measured["expansion"]["q"]["sites"][key]
            if not updated:
                result.append((location, radius, 39, earlier["mean_over_cosmic"],
                               earlier["proper_over_H"], ""))
                continue
            for z in ("39", "29"):
                row = updated[z]["radii"][str(radius)]["sites"][location]
                assert row["xyz"] == pos
                if z == "39":
                    assert math.isclose(row["D"], earlier["proper_over_H"], abs_tol=2.e-11)
                    assert math.isclose(row["density"], earlier["mean_over_cosmic"], abs_tol=2.e-11)
                result.append((location, radius, int(z), row["density"], row["D"], row["C"]))
    assert len(result) == (24 if updated else 20)
    return result


def render(rows):
    early = min(r[2] for r in rows) == 39
    mpl.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans", "axes.labelsize": 10,
                         "xtick.labelsize": 9, "ytick.labelsize": 9, "axes.linewidth": .78,
                         "pdf.fonttype": 42, "savefig.dpi": 210})
    fig, ax = plt.subplots(2, 2, sharex=True, figsize=(7.25, 5.35))
    fig.subplots_adjust(hspace=0., wspace=.25, left=.112, right=.984, bottom=.113, top=.967)
    for j, (site, header) in enumerate((("g451", "G451 in QUMOND"), ("q_parent", "QUMOND parent peak"))):
        for i, ylabel in enumerate((r"Expansion rate $D$", r"Gas density $\rho / \bar{\rho}$")):
            a = ax[i,j]
            allvals = []
            for radius, colour, mark, style in [(4,"#bc4b22","s","-"), (2,"#12688d","o","--")]:
                data = [r for r in rows if r[0] == site and r[1] == radius]
                zs, vals = zip(*[(r[2],r[4-i]) for r in data])
                allvals.extend(vals)
                a.plot(zs, vals, linestyle=style, marker=mark, color=colour, ms=5.2,
                       markerfacecolor="white" if radius == 2 else colour, mew=1.05,
                       lw=1.45, zorder=3, label=fr"{25*radius/256:.3f} $h^{{-1}}$ cMpc")
            a.set_xlim(89,35 if early else 25)
            a.set_xticks([85,75,65,55,45] + ([39] if early else [35,29]))
            a.grid(axis="y", color="#dee4e7", lw=.48, zorder=0)
            a.tick_params(direction="in", top=True, right=True, pad=4)
            a.yaxis.set_major_locator(MaxNLocator(nbins=5, prune="both"))
            ref = 1
            lo,hi = min(allvals+[ref]), max(allvals+[ref])
            span = hi-lo
            rising = allvals[-1] > allvals[0]
            a.set_ylim(lo-span*(.33 if rising else .12), hi+span*(.14 if rising else .34))
            a.axhline(ref, lw=.88, color="#55636f", linestyle=":", zorder=2)
            if i == 0 and lo < 0:
                a.axhline(0, lw=.86, color="#303e49", zorder=2)
            if i == 0:
                a.text(.045,.935 if not rising else .065, header, ha="left",
                       va="top" if not rising else "bottom", transform=a.transAxes)
            else:
                a.set_xlabel("Redshift $z$")
                a.legend(loc="upper left" if not rising else "lower left", frameon=False,
                         handlelength=2.2, borderpad=.35, labelspacing=.26, fontsize=9, handletextpad=.45)
            if j == 0:
                a.set_ylabel(ylabel)
    fig.savefig(root/"g451_qflow.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(root/"g451_qflow.png")
    plt.close(fig)


if __name__ == "__main__":
    rows = history()
    with (root/"history.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["position", "radius_cells","redshift","gas_density_over_mean","D","C"])
        writer.writerows(rows)
    render(rows)
