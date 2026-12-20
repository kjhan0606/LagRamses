"""Score the frozen predictions and isolate the two acceleration contrasts."""
import csv
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

a = np.arange(60, 391, 30)
r = a*(4040*np.pi/648000)
tab = np.loadtxt("iorio.txt")
rows = tab[np.isin(tab[:, 0], a)]
np.testing.assert_array_equal(a, rows[:, 0])
vrot, erot, va, vc, ec = rows[:, [2, 3, 4, 6, 7]].T
np.testing.assert_allclose(np.hypot(vrot, va), vc, atol=.008)
W = np.eye(12)[[6, 7]]-np.sqrt(r[[6, 7]]/r[[3, 4]])[:, None]*np.eye(12)[[3, 4]]
with open("observations.csv") as f:
    ref = {(t["data"], t["corr"]): t for t in csv.DictReader(f)}
raw = np.genfromtxt("curves.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
groups = sorted(set(zip(raw["mesh"], raw["h"], raw["ml"], raw["halo"])))
assert len(groups) == 84
curves = {}
for n, h, ml, halo in groups:
    t = raw[(raw["mesh"] == n) & (raw["h"] == h) & (raw["ml"] == ml) & (raw["halo"] == halo)]
    np.testing.assert_array_equal(t["angle"], a)
    np.testing.assert_array_equal(t["vq"], curves.setdefault((int(n), h, ml, "Q"), t["vq"]))
    curves[int(n), h, ml, str(halo)] = t["v"]
out = []
for obs, v, e in [("circular", vc, ec), ("rotation", vrot, erot)]:
    for corr in ("diagonal", "exponential_1kpc"):
        rho = np.eye(12) if corr == "diagonal" else np.exp(-abs(r[:, None]-r))
        C = rho*np.outer(e, e)
        S = W@C@W.T
        check = ref[obs, corr]
        np.testing.assert_allclose(np.r_[W@v, np.sqrt(S.diagonal()), S[0, 1]/np.sqrt(S.diagonal().prod())],
                                   [float(check[k]) for k in ("dv1", "dv2", "err1", "err2", "correlation")])
        for (n, h, ml, name), p in curves.items():
            d = p-v
            u = W@d
            # Project residuals onto the two measured directions in the C^-1 metric.
            part = C@W.T@np.linalg.solve(S, u)
            rest = d-part
            np.testing.assert_allclose(W@rest, 0., atol=1.e-11)
            total = d@np.linalg.solve(C, d)
            pair = u@np.linalg.solve(S, u)
            other = rest@np.linalg.solve(C, rest)
            np.testing.assert_allclose(total, pair+other, atol=1.e-10)
            out.append(dict(data=obs, cov=corr, mesh=n, h=h, ml=ml, model=name,
                            rms=np.sqrt(np.mean(d**2)), bias=d.mean(), minimum=d.min(), maximum=d.max(),
                            U1=(W@p)[0], U2=(W@p)[1], sq_all=total, sq_pair=pair, sq_other=other))
assert len(out) == 384
with open("scores.csv", "x") as f:
    w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(out)
nominal = [t for t in out if t["data"] == "circular" and t["cov"] == "diagonal"
           and t["mesh"] == 1024 and t["ml"] == .5 and t["h"] == .2
           and t["model"] in ("Q", "sphere", "plane114_104")]
def envelope(key):
    vals = [t[key] for t in out if t["data"] == "circular" and t["cov"] == "diagonal"
            and t["model"].startswith("plane")]
    return [min(vals), max(vals)]
print(json.dumps(dict(nominal=nominal, plane={k: envelope(k) for k in ("U1", "U2", "minimum", "rms")}),
                 indent=2, allow_nan=False))

plt.rcParams.update({"font.size": 11, "xtick.direction": "in", "ytick.direction": "in"})
fig, (ax, bx) = plt.subplots(2, 1, figsize=(6.5, 6.4), sharex=True, gridspec_kw={"height_ratios": [1.4, 1]})
fig.subplots_adjust(hspace=0, left=.14, right=.98, bottom=.1, top=.98)
ax.errorbar(a, vc, ec, fmt="o", ms=4, capsize=2, color="black", label="Iorio et al.", zorder=4)
bx.fill_between(a, -ec, ec, color=".87")
bx.axhline(0., color=".28", lw=.8)
for name, label, color, style in [("Q", "QUMOND", "#1864AB", "-"),
                                  ("plane114_104", "Disc + m11b", "#BA3900", "-"),
                                  ("sphere", "Disc + spherical m11b", "#79487C", "--")]:
    p = curves[1024, .2, .5, name]
    ax.plot(a, p, color=color, ls=style, lw=1.8, label=label)
    bx.plot(a, p-vc, color=color, ls=style, lw=1.8)
ax.set(xlim=(45, 405), ylim=(-2, 70), ylabel=r"$V_{\rm c}$ (km s$^{-1}$)")
ax.text(.035, .91, "DDO 154", transform=ax.transAxes)
ax.legend(frameon=False, ncol=2, loc="lower right", fontsize=11, columnspacing=1.)
bx.set(ylim=(-14, 17), ylabel=r"$V_{\rm model}-V_{\rm obs}$ (km s$^{-1}$)", xlabel="Radius (arcsec)", xticks=a)
bx.text(.035, .065, "Grey band shows the quoted errors", transform=bx.transAxes)
ax.set_yticks(np.arange(10, 71, 10))
for panel in (ax, bx):
    panel.tick_params(top=True, right=True)
fig.savefig("speeds.png", dpi=150)
fig.savefig("speeds.pdf")
