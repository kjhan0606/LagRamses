"""Separate broad radial trends from local rotation curve structure in projected FIRE velocities."""
import csv

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    with open(name+".csv", "x", newline="") as stream:
        out = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


raw, checks = read("components"), read("bias")
runs, summary = [], []
x = np.arange(1.75, 9.5, .5)
basis = np.stack([np.ones_like(x), x-x.mean()], axis=1)
orth = np.linalg.qr(basis)[0]
project = orth@orth.T
identity = np.eye(len(x))
np.testing.assert_allclose(project@project, project, atol=1.e-12)
operators = {"all": identity, "linear": project, "residual": identity-project}
for j in (2, 4):
    op = identity[j:-j]-.5*(identity[:-2*j]+identity[2*j:])
    np.testing.assert_allclose(op@basis, 0., atol=1.e-12)
    operators["local"+str(j//2)] = op


def rms(y):
    return np.sqrt(np.mean(y*y))


for galaxy in ("m11i", "m11e"):
    for mask in ("full", "in_range"):
        for inc in (40, 60, 75):
            for az in range(0, 360, 45):
                def match(t):
                    return (t["halo"], t["mask"], int(t["inc"]), int(t["az"])) == (galaxy, mask, inc, az)
                rows = [t for t in raw if match(t)]
                check, = [t for t in checks if match(t) and t["sense"] == "input" and float(t["beam"]) == 1.]
                def get(key):
                    return np.array([float(t[key]) for t in rows])
                np.testing.assert_allclose(get("R"), x)
                data = np.stack([get(k) for k in ("L", "Q", "gas", "phi", "vr", "vz")])
                cases = {}
                for name, op in operators.items():
                    l, q, v, p, r, z = data@op.T
                    d = q-l
                    gap = rms(v-l)**2-rms(v-q)**2
                    terms = [-rms(d)**2, 2*np.mean(d*(p-l)), 2*np.mean(d*r), 2*np.mean(d*z)]
                    np.testing.assert_allclose(sum(terms), gap, atol=2.e-7)
                    row = dict(halo=galaxy, mask=mask, inc=inc, az=az, mode=name,
                               sep=rms(d), total=rms(v-l), Q=rms(v-q), gap=gap, lag=terms[1],
                               radial=terms[2], vertical=terms[3], phi_Q=int(rms(p-q)<rms(p-l)),
                               score=float(check["resolved"]))
                    cases[name] = row
                    runs.append(row)
                np.testing.assert_allclose(cases["all"]["gap"], float(check["gap"]), atol=1.e-7)
                for k in ("sep", "total", "Q", "gap"):
                    exponent = 1 if k == "gap" else 2
                    np.testing.assert_allclose(cases["all"][k]**exponent,
                        cases["linear"][k]**exponent+cases["residual"][k]**exponent, atol=1.e-8)

        for name in operators:
            sel = [t for t in runs if (t["halo"], t["mask"], t["mode"]) == (galaxy, mask, name)]
            assert len(sel) == 24
            def col(key):
                return np.array([t[key] for t in sel])
            passed = col("score") >= .8
            summary.append(dict(halo=galaxy, mask=mask, mode=name, sep=np.median(col("sep")),
                                power=np.mean(col("sep")**2), total=np.median(col("total")),
                                Q=np.median(col("Q")), nearer_Q=sum(col("gap")>0),
                                phi_Q=sum(col("phi_Q")), pass80=sum(passed),
                                pass80_Q=sum(col("gap")[passed]>0), gap=np.mean(col("gap")),
                                lag=np.mean(col("lag")), radial=np.mean(col("radial")),
                                vertical=np.mean(col("vertical"))))
write("metrics", runs)
write("summary", summary)

plt.rcParams.update({"font.size":11, "pdf.fonttype":42})
fig, axes = plt.subplots(1, 2, figsize=(9., 4.4), sharex=True, sharey=True)
fig.subplots_adjust(left=.185, bottom=.16, top=.98, right=.98, wspace=0)
for ax, halo in zip(axes, ("m11i", "m11e")):
    ax.set_xscale("log")
    ax.set_xlim(.01, 250.)
    ax.set_ylim(-.6, 6.5)
    ax.set_yticks(range(5), ["2 kpc contrast", "1 kpc contrast", "Residual", "Linear trend", "Full curve"])
    ax.text(.05, .95, halo, transform=ax.transAxes, va="top")
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.grid(axis="x", color=".91")
    ax.set_xlabel(r"RMS speed difference (km s$^{-1}$)")
    for key, offset, title, color in [("sep", .13, "QUMOND vs total", "#17609a"),
                                       ("total", -.13, "Gas vs total", "#b44514")]:
        for j, name in enumerate(operators):
            y = 4-j+offset
            vals = [t[key] for t in runs if (t["halo"], t["mask"], t["mode"]) == (halo, "full", name)]
            assert min(vals) > .01 and max(vals) < 250.
            lo, mid, hi = np.percentile(vals, [16, 50, 84])
            ax.plot([lo, hi], [y]*2, lw=2., color=color)
            ax.plot(mid, y, "o", color=color, ms=5., label=title if not j else None)
    ax.legend(loc="upper right", frameon=False, labelspacing=.25)
for ext in ("pdf", "png"):
    fig.savefig("contrast."+ext, dpi=155)
print("PROJECTED_SHAPE_VERIFIED")
