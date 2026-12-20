"""Separate the information in a smooth power law from departures in four recovered rings."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

with np.load("local.npz", allow_pickle=False) as f:
    d, base, a, b, snrs = (f[k] for k in ("cube", "base", "a", "b", "snrs"))
with open("scores.csv") as file:
    ref = {(int(t["beam"]), t["model"], int(t["snr"])): t for t in csv.DictReader(file)
           if t["method"] == "calibrated"}
assert len(ref) == 18 and d.shape == (2, 8, 3, 128, 9, 3)
# D = log10(g_out/g_in). Multiplying all recovered speeds by c*R^alpha
# adds 2*alpha*ell to D. Orthogonal projection removes any such tilt.
ell = np.log10(b/a)
Q, _ = np.linalg.qr(ell[:, None], mode="complete")
np.testing.assert_allclose(Q.T@Q, np.eye(3), atol=1.e-14)
np.testing.assert_allclose((base+0.7*ell)@Q[:, 1:], base@Q[:, 1:], atol=1.e-14)
modes = {"full": np.eye(3), "slope": Q[:, :1], "curvature": Q[:, 1:]}
names = {1: "total", 3: "local", 4: "empirical"}
rows, details = [], []
for bi in range(2):
    for si, snr in enumerate(snrs):
        x = d[bi, :, si]
        for j, model in names.items():
            old = ref[bi+1, model, snr]
            delta = base[bi, :, 2]-base[bi, :, j]
            for label, B in modes.items():
                ans = []
                for fold in (0, 1):
                    test = np.arange(8)%2 == fold
                    train = x[~test].reshape(-1, 9, 3)
                    train = train[np.isfinite(train[:, [2, j]]).all(axis=(1, 2))]
                    q, alt = train[:, 2]@B, train[:, j]@B
                    cov = np.atleast_2d((np.cov(q.T)+np.cov(alt.T))/2)
                    diff = q.mean(axis=0)-alt.mean(axis=0)
                    mid = (q.mean(axis=0)+alt.mean(axis=0))/2
                    w = np.linalg.solve(cov, diff)
                    if label == "curvature":
                        np.testing.assert_allclose(ell@(B@w), 0., atol=1.e-11)
                    for ai in np.where(test)[0]:
                        v = x[ai]
                        u = v[np.isfinite(v[:, [2, j, 6, j+4]]).all(axis=(1, 2))]
                        hit = ((u[:, 2]@B-mid)@w > 0).sum()
                        reject = ((u[:, j]@B-mid)@w <= 0).sum()
                        ans.append((len(u), hit, reject))
                        details.append(dict(beam=bi+1, snr=snr, model=model, mode=label, angle=45*ai,
                                            n=len(u), hit=hit, reject=reject, sep=np.sqrt(diff@w)))
                n, h, r = np.sum(ans, axis=0)
                accuracy = (h+r)/(2*n)
                assert n == int(old["valid"])
                if label == "full":
                    np.testing.assert_allclose([accuracy, h/n, r/n],
                                               [float(old[t]) for t in ("balanced", "fraction_Q", "fraction_other")],
                                               atol=1.e-14, rtol=0)
                part = delta@B@B.T
                power = np.sum(part**2, axis=1)/np.sum(delta**2, axis=1)
                views = [(i+k)/(2*m) for m, i, k in ans]
                rows.append(dict(beam=bi+1, snr=snr, model=model, mode=label, n=n, balanced=accuracy,
                                 true_Q=h/n, true_other=r/n, min_angle=min(views), max_angle=max(views),
                                 median_squared_fraction=np.median(power),
                                 median_rms_dex=np.median(np.sqrt(np.mean(part**2, axis=1)))))
for name, table in (("split", rows), ("angles", details)):
    with open(name+".csv", "x", newline="") as file:
        writer = csv.DictWriter(file, list(table[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42})
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True)
fig.subplots_adjust(left=.105, right=.985, bottom=.19, top=.97, wspace=0.)
for ax, model, desc in zip(axes, ("total", "empirical"), (r"FIRE-2 $\Lambda$CDM", "empirical RAR")):
    ax.set(xlim=(-.35, 2.35), ylim=(43, 124), xticks=range(3), xticklabels=snrs,
           yticks=range(50, 101, 10), xlabel="Peak integrated intensity S/N")
    ax.axhline(50, color="0.65", lw=.9, ls=":")
    ax.text(.05,.96,"QUMOND vs. "+desc, transform=ax.transAxes, va="top")
    for label, color, marker, title in (("full", "#005477", "o", "All contrasts"),
                                        ("curvature", "#bc4c10", "s", "Slope removed")):
        for beam in (1, 2):
            series = [100*r["balanced"] for r in rows if r["model"] == model and
                      r["mode"] == label and r["beam"] == beam]
            ax.plot(np.arange(3)+.045*(2*beam-3), series, marker=marker, color=color,
                    mfc=color if beam == 1 else "white", ls="-" if beam == 1 else "--", ms=5,
                    label=title if beam == 1 else None)
    ax.tick_params(direction="in", right=True, top=True)
axes[0].set_ylabel("Balanced accuracy (%)")
axes[0].legend(frameon=False, loc="upper left", bbox_to_anchor=(.01,.895), borderpad=.35,
               labelspacing=.25, handlelength=1.5)
axes[1].text(.05,.85,"Filled, solid   1 kpc beam\nOpen, dashed   2 kpc beam",
             transform=axes[1].transAxes, va="top", linespacing=1.45)
fig.savefig("split.pdf")
fig.savefig("split.png", dpi=170)
print("FIRE_SLOPE_VERIFIED")
