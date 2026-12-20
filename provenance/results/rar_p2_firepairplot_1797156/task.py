"""Plot recovery versus sensitivity and check sign correlations in the outer disc."""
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
        out = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


with np.load("raw.npz", allow_pickle=False) as src:
    cube, clean, inner, outer, snrs, angles = [src[k] for k in ("cube", "clean", "inner", "outer", "snrs", "angles")]
assert cube.shape == (2, 8, 3, 128, 5, 8)
mask = inner > 7.
assert mask.sum() == 3
rates, intervals = [], []
catalog = read("calibration")
full = read("full")
for j, beam in enumerate((1, 2)):
    for k, snr in enumerate(snrs):
        use = cube[j, :, k][:, :, :, mask]
        for m, source in enumerate(("gas", "L", "Q")):
            ref, = [r for r in catalog if r["subset"] == "outer" and r["source"] == source
                    and (int(r["beam"]), int(r["snr"])) == (beam, snr)]
            ok = np.isfinite(use[:, :, [m, 3, 4]]).all(axis=(2, 3))
            y, l, q = [use[:, :, idx] for idx in (m, 3, 4)]
            near = np.sum((y-l)**2, axis=2) > np.sum((y-q)**2, axis=2)
            neg = np.all(y < 0, axis=2)
            assert [int(ref[t]) for t in ("ok", "near_Q", "negative_all")] == [
                ok.sum(), (ok & near).sum(), (ok & neg).sum()]
            for index, angle in enumerate(angles):
                cut = ok[index]
                vals = y[index, cut]
                indices = clean[j, index, m, mask]
                intervals.append(dict(beam=beam, snr=snr, angle=angle, source=source,
                                      ok=cut.sum(), near_Q=near[index, cut].sum(), negative=neg[index, cut].sum(),
                                      clean_negative=int(np.all(indices < 0)),
                                      clean_mean=np.mean(indices), median=np.median(vals.mean(axis=1))))
            empirical = neg[ok].mean()
            # Calculate the independent product per direction first. This keeps
            # different viewing geometries out of the test for dependence.
            expected = sum(sel.sum()*np.prod((v[sel] < 0).mean(axis=0))
                           for v, sel in zip(y, ok))/ok.sum()
            f, = [r for r in full if int(r["angle"]) == -1
                  and (int(r["beam"]), int(r["snr"])) == (beam, snr)]
            rates.append(dict(beam=beam, snr=snr, source=source, ok=ok.sum(), near_Q=near[ok].mean(),
                              all_negative=empirical, independent=expected,
                              full_Q=int(f[source+"_closer_Q"])/int(f["ok"]),
                              full_ok=int(f["ok"]), largest=max(t[s].mean() for t, s in zip(near, ok)),
                              smallest=min(t[s].mean() for t, s in zip(near, ok))))
write("rates", rates)
write("intervals", intervals)

plt.rcParams.update({"font.size":11, "pdf.fonttype":42, "axes.linewidth":.8})
fig, axes = plt.subplots(1, 2, figsize=(8.9, 4.4), sharey=True)
fig.subplots_adjust(wspace=0, left=.104, right=.983, top=.978, bottom=.155)
for ax, beam in zip(axes, (1, 2)):
    for source, title, color, marker, style, field in [
            ("Q", "Circular QUMOND", "#b04f08", "s", "-", "near_Q"),
            ("gas", "FIRE gas", "#1c5f92", "o", "-", "near_Q"),
            ("L", "Circular Newtonian", "#158063", "^", "-", "near_Q"),
            ("gas", "FIRE gas, full curve", "#1c5f92", "x", "--", "full_Q")]:
        vals = [t[field]*100 for t in rates if t["beam"] == beam and t["source"] == source]
        ax.plot([0, 1, 2], vals, linestyle=style, lw=1.6, marker=marker, label=title, color=color, ms=6.)
    ax.set(xlim=(-.25, 2.25), ylim=(-6, 149), xticks=[0, 1, 2], xticklabels=snrs,
           yticks=[0, 25, 50, 75, 100], xlabel="Peak S/N in integrated brightness")
    ax.text(.05, .955, f"{beam} kpc beam", va="top", transform=ax.transAxes)
    ax.grid(axis="y", color=".91")
    ax.tick_params(direction="in", top=True, right=True)
    ax.legend(loc="upper right", frameon=False, labelspacing=.18, borderaxespad=.45)
axes[0].set_ylabel("Views and trials closer to QUMOND (%)")
for ext in ("pdf", "png"):
    fig.savefig("pairs."+ext, dpi=160)
print("PAIR_PLOT_VERIFIED")
