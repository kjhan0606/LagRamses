"""Which differential velocity errors could undo the sign or ordering for each pair?"""
import csv

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name+".csv", "x", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def key(r):
    return r["halo"], float(r["pixel"]), float(r["beam"]), int(r["angle"])


def bound(vi, vo, a, b, target):
    # The limiting error is reached by equal and opposite shifts in the
    # two fitted speeds. Work in speed space to avoid linearizing log g.
    ratio = np.sqrt(b/a) * 10**(target/2)
    shift = (vo - ratio*vi)/(1 + ratio)
    assert vi+shift > 0 and vo-shift > 0
    np.testing.assert_allclose(2*np.log10((vo-shift)/(vi+shift)) + np.log10(a/b), target, atol=1.e-12)
    return abs(shift)


speeds = {(key(t), float(t["radius"])): float(t["fit"]) for t in read("rings")}
rows = []
for t in read("differences"):
    if float(t["limit"]) > .03 or not int(t["positive"]):
        continue
    a, b = float(t["a"]), float(t["b"])
    vi, vo = speeds[key(t), a], speeds[key(t), b]
    gas = float(t["gas"])
    x = np.array([float(t[p+"total"]) for p in ("", "mid_", "wide_")])
    q = np.array([float(t[p+"Q"]) for p in ("", "mid_", "wide_")])
    near = np.abs(gas-x) < np.abs(gas-q)
    margin = min(bound(vi, vo, a, b, v) for v in (x+q)/2)
    rows.append(dict(halo=t["halo"], pixel=float(t["pixel"]), beam=float(t["beam"]),
                     angle=int(t["angle"]), a=a, b=b, regular=int(t["regular"]),
                     gas=gas, total=x[0], Q=q[0], low_total=x.min(), high_total=x.max(),
                     low_Q=q.min(), high_Q=q.max(), gas_sign=bound(vi, vo, a, b, 0.),
                     order_margin=margin if np.all(near == near[0]) else 0.,
                     total_nearer=int(near[0]), total_all=int(near.all())))
write("margins", rows)

# Only m11b was regular in all eight primary views.
sample = [r for r in rows if r["halo"] == "m11b"]
pairs = sorted(set((r["a"], r["b"]) for r in sample))
assert len(pairs) == 8
summary = []
for a, b in pairs:
    for scope in ("primary", "all"):
        group = [r for r in sample if (r["a"], r["b"]) == (a, b) and
                 (scope == "all" or (r["pixel"], r["beam"]) == (.05, 1.))]
        assert len(group) == (8 if scope == "primary" else 48)
        out = dict(a=a, b=b, scope=scope, views=len(group),
                   total_all=sum(v["total_all"] for v in group),
                   min_sign=min(v["gas_sign"] for v in group),
                   min_order=min(v["order_margin"] for v in group),
                   gas_min=min(v["gas"] for v in group), gas_max=max(v["gas"] for v in group),
                   total_min=min(v["low_total"] for v in group), total_max=max(v["high_total"] for v in group),
                   Q_min=min(v["low_Q"] for v in group), Q_max=max(v["high_Q"] for v in group))
        summary.append(out)
        print(a, b, scope, out["total_all"], out["min_sign"], out["min_order"])
write("summary", summary)

plt.rcParams.update({"font.size":10, "pdf.fonttype":42, "axes.linewidth":.8})
fig, (left, right) = plt.subplots(1, 2, figsize=(8.5, 4.12), gridspec_kw={"width_ratios":[.92, 1.15]})
fig.subplots_adjust(left=.084, bottom=.152, top=.98, right=.98, wspace=.42)
blue, orange, green = "#225891", "#b54d16", "#007758"
beams = [0., 1., 2.]
views = [r for r in read("views") if r["halo"] == "m11b" and float(r["pixel"]) == .05]
for dx, field, label, color in [(-.075, "raw_gap", "Intrinsic curves", "#92628a"),
                                (.075, "gap", "Projected curves", blue)]:
    data = np.array([[float(r[field]) for r in views if float(r["beam"]) == beam] for beam in beams])
    assert data.shape == (3, 8)
    x = np.array(beams) + dx
    left.scatter(np.repeat(x, 8), data.ravel(), s=15, alpha=.6, c=color, edgecolors="none")
    left.plot(x, np.median(data, axis=1), "D-", ms=5, color=color, label=label)
left.axhline(0., color=".36", lw=.85, ls="--")
left.set(xticks=beams, xlim=(-.32, 2.32), ylim=(-3., 16.5), xlabel="Beam FWHM (kpc)",
         ylabel=r"RMS$_{\rm Q}$ − RMS$_{\rm total}$ (km s$^{-1}$)")
left.legend(loc="upper left", frameon=False, fontsize=10)
left.text(.96, .96, "m11b", ha="right", va="top", transform=left.transAxes)
idx = np.arange(len(pairs))
for delta, field, label, color, marker in [(-.22, "total", "Total", blue, "s"), (0., "gas", "Gas", green, "o"),
                                            (.22, "Q", "QUMOND", orange, "^")]:
    values = np.array([[r[field] for r in sample if r["pixel"] == .05 and r["beam"] == 1.
                        and (r["a"], r["b"]) == pair] for pair in pairs])
    assert values.shape == (8,8)
    right.hlines(idx + delta, values.min(axis=1), values.max(axis=1), color=color, lw=1.4)
    right.plot(np.median(values, axis=1), idx+delta, marker, ms=4.4, label=label, color=color)
right.axvline(0., color=".5", ls="--", lw=.8, zorder=-1, ymax=.885)
right.set(yticks=idx, yticklabels=[f"{a:.2f}–{b:.2f}" for a,b in pairs],
          xlabel=r"$\log_{10}(g_{\rm out}/g_{\rm in})$", ylabel="Radii (kpc)", ylim=(7.55,-1.7))
right.legend(loc="upper center", frameon=False, fontsize=10, ncol=3, columnspacing=.75,
             handlelength=1.1, handletextpad=.15)
for ax in (left, right):
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.grid(axis="y", color=".92", lw=.5)
    ax.set_axisbelow(True)
fig.savefig("rotation.pdf")
fig.savefig("rotation.png", dpi=165)
print("FIRE_SIGN_VERIFIED")
