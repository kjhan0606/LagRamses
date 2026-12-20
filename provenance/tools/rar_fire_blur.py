"""Resolution dependence of projected acceleration ratios at the same four radii."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(file):
    with open(file+".csv") as f:
        return list(csv.DictReader(f))


def write(file, rows):
    with open(file+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def rms(v):
    return np.sqrt(np.mean(v*v))


rr = np.array([7.75, 8.25, 9.75, 10.25])
i, j = [0, 0, 1], [2, 3, 3]
ell = np.log10(rr[j]/rr[i])
angles = np.arange(0, 360, 45)
data = [t for t in read("rings") if t["dx"] == "0.1"]
ref = [t for t in read("slopes") if t["dx"] == "0.1"]
for row in read("core"):
    if row["halo"] == "m11b" and row["pixel"] == "0.1" and float(row["radius"]) in rr:
        assert row["use"] == "1"
        data.append(dict(row, host="m11b", gas=row["fit"]))
results, summary = [], []
for host in ("m11b", "m11c", "m11v"):
    group = []
    for angle in angles:
        contrasts, keep, closer = [], [], []
        for beam in (1, 2):
            use = [t for t in data if t["host"] == host and int(t["angle"]) == angle and float(t["beam"]) == beam]
            np.testing.assert_array_equal([float(t["radius"]) for t in use], rr)
            V = np.array([[float(t[k]) for t in use] for k in ("total", "Q", "gas")])
            assert V.min() > 0
            D = 2*np.log10(V[:, j]/V[:, i])-ell
            contrasts.append(D)
            if host != "m11b":
                old, = [t for t in ref if t["host"] == host and int(t["angle"]) == angle and float(t["beam"]) == beam]
                np.testing.assert_allclose(D@ell/(ell@ell), [float(old[k]) for k in ("total", "Q", "gas")], atol=1.e-10)
            else:
                old = use[0]
            keep.append(int(old["regular"]))
            closer.append(int(rms(D[2]-D[1]) < rms(D[2]-D[0])))
        change = contrasts[1]-contrasts[0]
        sep = rms(contrasts[1][0]-contrasts[1][1])
        assert sep > 0
        diff = [rms(change[2]-change[t]) for t in (0,1)]
        group.append(dict(host=host, angle=angle, regular1=keep[0], regular2=keep[1], Q1=closer[0], Q2=closer[1],
                          sep2=sep, total_change=diff[0], Q_change=diff[1], ratio=min(diff)/sep,
                          total_error=rms(contrasts[1][2]-contrasts[1][0]), Q_error=rms(contrasts[1][2]-contrasts[1][1])))
    results.extend(group)
    ratios = np.array([t["ratio"] for t in group])
    summary.append(dict(host=host, n=len(group), min_ratio=ratios.min(), median_ratio=np.median(ratios),
                        max_ratio=ratios.max(), beyond=int((ratios>1).sum()), Q2=sum(t["Q2"] for t in group),
                        regular2=sum(t["regular2"] for t in group), regular1=sum(t["regular1"] for t in group)))
write("paired", results)
write("summary", summary)
fig, axes = plt.subplots(2, 2, figsize=(8., 6.6))
fig.subplots_adjust(left=.095, right=.985, bottom=.09, top=.98, wspace=.29, hspace=.31)
plt.rcParams["pdf.fonttype"] = 42
colors = ["#235e9a", "#ba4e16", "#222222"]
labels = ["Total field", "QUMOND", "Gas"]
m = [r for r in ref if r["host"]=="m11c" and int(r["angle"])==45]
s = [r for r in data if r["host"]=="m11c" and int(r["angle"])==45 and float(r["beam"])==2]
def col(rows, key):
    return np.array([float(r[key]) for r in rows])
b = col(m,"beam")
ax, bx, cx, ex = axes.ravel()
for k, (name, color, mark) in enumerate(zip(("total","Q","gas"), colors, ("s","^","o"))):
    ax.plot(rr, col(s,name), marker=mark, color=color, label=labels[k], lw=1.6, ms=5)
    bx.plot(b, col(m,name), marker=mark, color=color, lw=1.6, ms=5)
ax.set(xlabel="Radius (kpc)", ylabel="Fitted speed (km/s)", ylim=(63, 120), xlim=(7.5,10.5))
ax.text(.05,.94,"m11c, 45°, 2 kpc beam",transform=ax.transAxes,va="top")
ax.legend(loc="upper left", bbox_to_anchor=(.01,.855), frameon=False, borderpad=.25, fontsize=10,
          ncol=3, handlelength=1.1, handletextpad=.35, columnspacing=.65)
bx.set(ylim=(-.31,.71),ylabel="Logarithmic acceleration slope")
bx.text(.05,.94,"Same four radii",transform=bx.transAxes,va="top")
for key, label, color, mark in zip(("vertical","radial","azimuthal"), ("Vertical","Radial","Azimuthal"),
                                   ("#7e459c","#13806f","#90510d"), ("v","d","o")):
    cx.plot(b, col(m,key),marker=mark,color=color,label=label,ms=5)
cx.axhline(0, color="0.65",lw=.8,ls=":")
cx.set(ylim=(-.9,1.34),ylabel="Contribution to slope change")
cx.legend(loc="upper left", frameon=False, ncol=3, handlelength=1.1, handletextpad=.35,
          columnspacing=.65, fontsize=10)
for k, host in enumerate(("m11b","m11c","m11v")):
    subset = [row for row in results if row["host"]==host]
    ex.scatter(k+.02*(angles/45-3.5),col(subset,"ratio"),s=27,c=colors[k],alpha=.85)
ex.axhline(1, ls=":", color="0.4",lw=1)
ex.set(yscale="log", xlim=(-.4,2.4), xticks=[0,1,2],xticklabels=["Core m11b","MHD+ m11c","MHD+ m11v"],
       ylabel="Change in residual / model gap")
ex.set_ylim(top=max(r["ratio"] for r in results)*4)
ex.text(.05,.94,"Beam change from 1 to 2 kpc",transform=ex.transAxes,va="top")
for t in (bx,cx):
    t.set(xticks=b, xlabel="Beam FWHM (kpc)")
for t in axes.ravel():
    t.tick_params(direction="in", top=True, right=True)
fig.savefig("motion.pdf")
fig.savefig("motion.png",dpi=150)
print("FIRE_BLUR_VERIFIED")
