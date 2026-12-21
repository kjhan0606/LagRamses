"""Cross-check every projected speed and report recovery by galaxy and geometry."""
from itertools import product
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt


def read(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with open(path, "x", newline="") as stream:
        wr = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def key(row):
    return (int(row["inc"]), float(row["beam"]), row["geometry"], int(row["az"]))


def check(raw, profiles):
    cases = {}
    for z in profiles:
        cases.setdefault(key(z), []).append(z)
    count = 0
    for row in raw:
        k = key(row)
        if row["status"] != "ok":
            assert row["closer"] == "failed" and k not in cases
            continue
        p = cases[k]
        np.testing.assert_array_equal([float(z["r"]) for z in p], np.arange(7.25, 14., .5))
        target = dict(native="injected_N", gas="gas", Q="injected_Q")[row["target"]]
        def acc(name):
            s = np.array([float(z[name]) for z in p])
            return np.log10(s**2 / np.arange(7.25, 14., .5))
        def delta(which):
            d = acc(target)-acc(which)
            return np.mean(d[-8:])-np.mean(d[:6])
        dn, dq = delta("thin_N"), delta("thin_Q")
        np.testing.assert_allclose([dn, dq, dq-dn], [float(row[z]) for z in ("native","Q","separation")],
                                   atol=2.e-13, rtol=0.)
        assert row["closer"] == ("tie" if abs(abs(dn)-abs(dq)) < .0001 else
                                 ("Q" if abs(dq) < abs(dn) else "native"))
        count += 1
    assert count == 3*len(cases)


hosts = ("m12i", "m12f", "m12m")
targets = ("native", "Q", "gas")
series = {}
summary, joint, selected = [], [], []
for j, host in enumerate(hosts):
    raw = read(f"sky{j}.csv")
    rings = read(f"recovered{j}.csv") if Path(f"recovered{j}.csv").exists() else []
    assert all(z["host"] == host for z in raw+rings) and len(raw) == 432
    check(raw, rings)
    records = {(key(z), z["target"]): z for z in raw}
    assert len(records) == len(raw)
    for inc, beam, geo in product((45,60,75), (.5,1.,2.), ("true","light")):
        meta = dict(host=host, inc=inc, beam=beam, geometry=geo)
        per = {}
        for name in targets:
            block = [records[(inc, beam, geo, az), name] for az in range(0,360,45)]
            per[name] = [z["closer"] for z in block]
            stats = {k:per[name].count(k) for k in ("native","Q","tie","failed")}
            assert sum(stats.values()) == 8
            def median(col):
                val = [float(z[col]) for z in block if z["status"] == "ok"]
                return np.median(val) if val else ""
            summary.append(dict(**meta, target=name, **stats, median_Q=median("Q"),
                                median_native=median("native"), median_sep=median("separation"),
                                median_i=median("fit_i")))
            if inc == 60 and beam == 1:
                selected.extend(block)
                series[host, geo, name] = block
        both = [g for n,q,g in zip(per["native"], per["Q"], per["gas"], strict=True)
                if n == "native" and q == "Q"]
        joint.append(dict(**meta, both_correct=len(both), gas_native=both.count("native"),
                          gas_Q=both.count("Q"), gas_tie=both.count("tie"), gas_failed=both.count("failed")))
write("counts.csv", summary)
write("paired.csv", joint)
write("primary.csv", selected)

fig, axes = plt.subplots(2, 3, figsize=(10., 6.), sharex=True, sharey=True,
                         gridspec_kw={"wspace":0, "hspace":0})
style = dict(native=("#27649b","o","Circular, ΛCDM"), Q=("#ba5e16","s","Circular, QUMOND"),
             gas=("#238050","^","Gas"))
limits = [.005, -.005]
for row, geo in enumerate(("light", "true")):
    for j, host in enumerate(hosts):
        ax = axes[row, j]
        ax.axhline(0, color=".4", lw=.85)
        ax.set_xlim(-23,338)
        ax.set_xticks([0,90,180,270])
        ax.tick_params(direction="in", top=True, right=True)
        for key in targets:
            group = series[host, geo, key]
            col, marker, label = style[key]
            x = [int(z["az"]) for z in group]
            y = [float(z["Q"]) if z["status"] == "ok" else np.nan for z in group]
            limits += [t for t in y if np.isfinite(t)]
            ax.plot(x, y, lw=1.05, color=col, marker=marker, ms=4, label=label)
        title = host + ("  inferred" if row == 0 else "  known")
        ax.text(.04,.95,title,va="top",transform=ax.transAxes, fontsize=10)
        if j == 0:
            ax.set_ylabel("Outer contrast (dex)")
        if row == 1:
            ax.set_xlabel("Azimuth (deg)")
        for z in series[host, geo, "gas"]:
            if z["status"] != "ok":
                ax.plot(int(z["az"]), .05, marker="x", color=".3", transform=ax.get_xaxis_transform())
span = max(limits)-min(limits)
axes[0,0].set_ylim(min(limits)-.19*span, max(limits)+.47*span)
axes[0,2].legend(loc="upper right", frameon=False, fontsize=10, handlelength=1.2,
                 labelspacing=.15, borderaxespad=.25)
fig.subplots_adjust(bottom=.1, left=.09, right=.985, top=.98)
fig.savefig("contrast.pdf")
fig.savefig("contrast.png", dpi=160)
plt.close(fig)
print("MW_SKY_COMPARISON_VERIFIED")
