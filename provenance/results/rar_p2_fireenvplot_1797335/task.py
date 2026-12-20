"""Compare the same external field across all three m11b meshes."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(name):
    with open(name+".csv") as f:
        return [{k: v if k in ("axis", "mode") else float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def write(name, rec):
    with open(name+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rec[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rec)


pairs = [(7.75, 9.75), (7.75, 10.25), (8.25, 10.25)]
grids = [256, 384, 512]
acc, values = {}, {}
for job, n in zip([1797315, 1797316, 1797313], grids, strict=True):
    for t in read(f"profiles_{job}"):
        assert t["n"] == n
        acc[n, t["axis"], t["external"], t["radius"]] = t
    for t in read(f"contrasts_{job}"):
        assert t["n"] == n
        values[n, t["axis"], t["external"], t["a"], t["b"]] = t
assert len(acc) == 3*19*4 and len(values) == 3*19*3
levels = [0., .003, .03, .1]
checks, results = [], []
for a, b in pairs:
    for strength in levels:
        cases = [("none", 0.)] if strength == 0 else [(axis, s*strength) for axis in ["normal", "x", "y"] for s in (1, -1)]
        rows = []
        for axis, amp in cases:
            q = np.array([values[n, axis, amp, a, b]["Q"] for n in grids])
            force = np.array([[acc[n, axis, amp, r]["Q"] for r in (a, b)] for n in grids])
            np.testing.assert_allclose(q, np.log10(force[:, 1]/force[:, 0]), atol=1.e-12)
            assert np.isfinite(q).all()
            angle = max(abs(values[n, axis, amp, a, b]["Q_256angles"]-v) for n, v in zip(grids, q))
            row = dict(a=a, b=b, axis=axis, ext=amp, fine=q[2], middle=q[0], wide=q[1],
                       angle=angle, resolution=max(abs(force[0]/force[2]-1)), box=max(abs(force[1]/force[0]-1)),
                       d_res=abs(q[2]-q[0]), d_box=abs(q[1]-q[0]),
                       min_Q=min(q), max_Q=max(q), tan=values[512, axis, amp, a, b]["max_tangential_rms"])
            rows.append(row)
            checks.append(row)
        results.append(dict(a=a, b=b, strength=strength, total=values[512, "none", 0., a, b]["total_256angles"],
                            count=len(rows), positive=sum(t["min_Q"] > 0 for t in rows),
                            negative=sum(t["max_Q"] < 0 for t in rows),
                            min_Q=min(t["min_Q"] for t in rows), max_Q=max(t["max_Q"] for t in rows),
                            **{k: max(t[k] for t in rows) for k in ("angle", "resolution", "box", "d_res", "d_box", "tan")}))
write("checks", checks)
write("sensitivity", results)

shell = {(t["mode"], t["a"], t["b"]): t["Q"] for t in read("shell")}
write("shell_effect", [dict(a=a, b=b, inner=shell["inner", a, b],
                            d_uniform=shell["uniform", a, b]-shell["inner", a, b],
                            d_resolved=shell["resolved", a, b]-shell["inner", a, b]) for a, b in pairs])
plt.rcParams.update({"font.size": 10, "legend.fontsize": 10, "axes.labelsize": 10, "pdf.fonttype": 42})
fig, axes = plt.subplots(1, 3, figsize=(9.4, 3.8), sharey=True, gridspec_kw={"wspace": 0})
fig.subplots_adjust(left=.10, right=.995, bottom=.20, top=.99)
symbols = [("normal", "o", "#31649d", "Normal"), ("x", "s", "#b44812", "Plane 1"), ("y", "^", "#137659", "Plane 2")]
lo = min(t["min_Q"] for t in checks)
hi = max(t["max_Q"] for t in checks)
for j, ((a, b), ax) in enumerate(zip(pairs, axes)):
    ax.set_xlim(-.42, 3.5)
    ax.set_ylim(lo-.017, hi+.022)
    ax.set_xticks(range(4), ["0", "0.003", "0.03", "0.1"])
    ax.tick_params(direction="in", top=True, right=True)
    ax.axhline(0, color=".4", ls="--", lw=.8, zorder=0)
    ax.text(.05, .95, f"{a:g}–{b:g} kpc", ha="left", va="top", transform=ax.transAxes)
    for axis, symbol, color, name in symbols:
        ax.scatter([], [], s=25, color=color, marker=symbol, label=name)
    for t in checks:
        if (t["a"], t["b"]) != (a, b):
            continue
        index = levels.index(abs(t["ext"]))
        if index:
            order = ["normal", "x", "y"].index(t["axis"])
            _, symbol, color, _ = symbols[order]
            x = index+.23*(order-1)+np.sign(t["ext"])*.052
        else:
            symbol, color, x = "D", "black", 0
        ax.vlines(x, t["min_Q"], t["max_Q"], color=color, lw=1.6)
        ax.scatter(x, t["fine"], facecolor=color if t["ext"] >= 0 else "white", edgecolor=color,
                   linewidth=.95, marker=symbol, s=21, zorder=4)
    if j == 1:
        ax.text(.50, .076, "Filled +    Open −", transform=ax.transAxes, ha="center")
    if j == 2:
        ax.text(.50, .076, "Bars span three grids", transform=ax.transAxes, ha="center")
    if j == 0:
        ax.legend(loc="lower center", frameon=False, ncol=3, handletextpad=.25, columnspacing=.55, handlelength=.8)
axes[0].set_ylabel(r"$\log_{10}(g_{\rm Q,out}/g_{\rm Q,in})$")
fig.text(.55, .047, r"External Newtonian acceleration $|{\bf g}_{\rm N,ext}|/a_0$", ha="center")
fig.savefig("environment.pdf")
fig.savefig("environment.png", dpi=145)
print("ENV_PLOT_VERIFIED")
