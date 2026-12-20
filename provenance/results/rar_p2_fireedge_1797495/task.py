"""Anchor a flexible spherical halo at the actual dark mass in several outer radii."""
import json
import sys
import numpy as np
sys.path.insert(0, ".")
from halo import GRIDS, cover, limits, linear_check, read, write

HOSTS = sorted({t['host'] for t in read('radii')})
assert len(HOSTS) == 8 and 'm11c' in HOSTS

G = 4.30091727003628e-6


def solve(r, bar, field, R, anchor, width):
    monotone = True
    x = np.r_[r, R]**3

    def interval(err):
        low, high = limits(r, bar, field, err)
        return np.r_[low, anchor*10**(-width)], np.r_[high, anchor*10**width]

    def feasible(err):
        lo, hi = interval(err)
        return np.all(cover(x, lo, monotone) <= hi+1.e-9)

    lo, hi = 0., 2000.
    if feasible(0.):
        hi = 0.
    else:
        assert feasible(hi)
        for _ in range(46):
            mid = .5*(lo+hi)
            if feasible(mid):
                hi = mid
            else:
                lo = mid
    assert linear_check(x, *interval(hi+1.e-4), monotone)
    if hi > 1.e-4:
        assert not linear_check(x, *interval(hi-1.e-4), monotone)
    return hi


data = {}
for name in ("core", "m11q", "m11c", "m11v"):
    for row in read(name):
        h, r = row.get("halo", name), float(row.get("R", row.get("radius")))
        data[h, r, int(row["n"])] = np.array([float(row[k]) for k in ("bar", "total", "Q")])

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = np.array([11., 12., 14., 16., 18., 20.])
constraints = read("constraints")
radii = read("radii")
mass, minimum, overview = [], [], []
for h in HOSTS:
    with np.load(h+".npz", allow_pickle=False) as f:
        dm = f["dm"]
    with open(h+".json") as f:
        prior = json.load(f)["dm"]
    distance = np.linalg.norm(dm[:, :3], axis=1)
    assert distance.max() <= 20.000001 and np.all(dm[:, 3] > 0)
    assert len(dm) == prior.get("n", prior.get("count"))
    enclosed = np.array([dm[distance <= rad, 3].sum() for rad in R])
    np.testing.assert_allclose(enclosed[-1], prior["mass_Msun"], rtol=1.e-9)
    for rad, val in zip(R, enclosed):
        mass.append(dict(h=h, r=rad, dm=val))
    for sample in ("full", "outer"):
        r = np.array(sorted(float(t["r"]) for t in radii if t["host"] == h and t["eligible"] == "1" and
                            (sample == "full" or float(t["r"]) > 7)))
        assert r[-1] <= 10.25 < min(R)
        f = np.array([[data[h, rad, n] for rad in r] for n in GRIDS])
        for mesh, end in (("fine", 1), ("range", 3)):
            for model, k in (("total", 1), ("Q", 2)):
                ref, = [t for t in constraints if t["host"] == h and t["sample"] == sample and
                        t["model"] == model and t["mesh"] == mesh and t["decreasing"] == "1"]
                for use in [[0], [1], [2], [3], [4], [5], [1, 5]]:
                    vals = [solve(r, f[:end, :, 0], f[:end, :, k], R[use], G*enclosed[use], w)
                            for w in (0., .05, .10, .15)]
                    assert max(np.diff(vals+[float(ref["kms"])])) < 1.e-6
                    if use == [5]:
                        np.testing.assert_allclose([vals[0], vals[3]], [float(ref["exact"]), float(ref["dex15"])],
                                                   atol=1.e-7, rtol=0.)
                    minimum.append(dict(host=h, sample=sample, model=model, mesh=mesh, r=R[use[0]],
                                        double=int(len(use)==2), free=ref["kms"], exact=vals[0], e05=vals[1],
                                        e10=vals[2], e15=vals[3]))
    print("passed", h, flush=True)
write("mass", mass)
write("minimum", minimum)
for sample in ("full", "outer"):
    for mesh in ("fine", "range"):
        for model in ("total", "Q"):
            for rad, joint in [(v, 0) for v in R]+[(12., 1)]:
                subset = [t for t in minimum if (t["sample"], t["mesh"], t["model"], t["r"], t["double"]) ==
                          (sample, mesh, model, rad, joint)]
                assert len(subset) == 8
                for width in ("free", "exact", "e05", "e10", "e15"):
                    a = np.array([float(t[width]) for t in subset])
                    overview.append(dict(sample=sample, mesh=mesh, model=model, r=rad, double=joint, width=width,
                                         median=np.median(a), maximum=a.max(), peak=subset[a.argmax()]["host"],
                                         above1=int(sum(a>1)), above3=int(sum(a>3))))
write("overview", overview)

assert all(int(t["combinations"]) == 0 for t in read("regular"))
matched = [t for t in read("matched") if t["sample"] == "outer" and t["selection"] == "all"]
statistics = []
for model in ("total", "Q"):
    for key in ("rms", "free"):
        subset = [t for t in matched if t["model"] == model]
        for label, test in (("mesh", lambda t:t["removed"]=="none"),
                            ("omit", lambda t:t["grid"]=="512" and t["removed"] in HOSTS)):
            a = [float(t[key]) for t in subset if test(t)]
            statistics.append(dict(model=model, score=key, vary=label, lo=min(a), hi=max(a)))
write("matched_summary", statistics)

plt.rcParams.update({"font.size": 10, "legend.fontsize": 10, "axes.labelsize": 10, "pdf.fonttype": 42})
fig, ax = plt.subplots(2, 1, figsize=(6.9, 6.35))
fig.subplots_adjust(left=.15, bottom=.09, top=.99, right=.98, hspace=.29)
color, pale = "#1a659b", "#c14a22"
xx = np.arange(len(HOSTS))
off = read("offsets")
for model, sym, shift, col, lab in (("total", "o", -.085, color, "FIRE-2 total"),
                                   ("Q", "s", .085, pale, "QUMOND")):
    group = {t["host"]: t for t in off if t["sample"] == "outer" and t["grid"] == "512" and t["model"] == model}
    mean, std = [[float(group[h][k]) for h in HOSTS] for k in ("mean", "within")]
    ax[0].errorbar(xx+shift, mean, yerr=std, capsize=3., fmt=sym, ms=5., color=col, label=lab, lw=1.25)
ax[0].set_ylim(-.27, .37)
ax[0].axhline(0, color=".45", lw=.8, ls=":", zorder=0)
ax[0].set_ylabel(r"$\Delta \log_{10}g$ (dex)")
ax[0].legend(loc="upper right", frameon=False, ncol=2, handletextpad=.2, columnspacing=.7)
ax[0].text(.023, .916, "Outer RAR residuals", transform=ax[0].transAxes)
peak = 0.
for rad, key, shift, col, marker, lab in [(20., "exact", -.16, ".4", "D", "20 kpc"),
                                          (12., "e10", 0., color, "o", "12 kpc, ±0.1 dex"),
                                          (12., "exact", .16, pale, "s", "12 kpc")]:
    sel = {t["host"]: t[key] for t in minimum if t["sample"] == "outer" and t["model"] == "Q"
           and t["mesh"] == "fine" and t["r"] == rad and not t["double"]}
    vals = [sel[h] for h in HOSTS]
    peak = max(peak, max(vals))
    ax[1].scatter(xx+shift, vals, s=30, marker=marker, color=col, label=lab, zorder=4)
    ax[1].vlines(xx+shift, 0., vals, lw=1.6, color=col)
ax[1].set_ylim(-.07*peak, peak*1.55)
ax[1].set_ylabel(r"Minimum error (km s$^{-1}$)")
ax[1].text(.023, .90, "Spherical halo fit to QUMOND", transform=ax[1].transAxes)
ax[1].legend(loc="upper left", bbox_to_anchor=(0., .89), frameon=False, ncol=3, handletextpad=.1, columnspacing=.9)
for panel in ax:
    panel.set_xticks(xx, HOSTS)
    panel.set_xlim(-.55, 7.55)
    panel.tick_params(direction="in", top=True, right=True)
fig.savefig("halos.pdf")
fig.savefig("halos.png", dpi=150)
print("OUTER_MASS_VERIFIED")
