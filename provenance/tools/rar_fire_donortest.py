"""Separate the effect of a galaxy's baryons from the population mean slope."""
import csv
from itertools import combinations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with open(name+".csv", "x", newline="") as f:
        out = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


radii = np.arange(7.25, 10., .5)
convert = (1.e6 / 3.0856775814913673e19) / radii
x = np.log(radii)
x -= x.mean()


def slope(v):
    assert v.min() > 0
    return np.log(v) @ x / (x @ x)


def rms(d):
    return np.sqrt(np.mean(np.square(d)))


def geometric(a):
    assert a.min() > 0
    return np.exp(np.mean(np.log(a), axis=0))


def subset(table, grid, pool):
    return [t for t in table if int(t["n"]) == grid and t["pool"] == pool]


curves, results, scores = map(read, ("curves", "results", "summary"))
angles, rates = map(read, ("angles", "rates"))
all_hosts = sorted({t["host"] for t in curves})
assert len(all_hosts) == 8
core = [h for h in all_hosts if h not in ("m11c", "m11v")]
models = ("hybrid", "mean_total", "Q", "empirical", "flat")
details, summary = [], []
for n in (512, 256, 384):
    for pool, hosts in (("all", all_hosts), ("core", core)):
        points = subset(curves, n, pool)
        ref = {t["host"]: t for t in subset(results, n, pool)}
        assert sorted(ref) == hosts
        cols = ("r", "bar", "speed", "Q", "empirical", "predicted")
        data = {}
        for h in hosts:
            rr = sorted([t for t in points if t["host"] == h], key=lambda t: float(t["r"]))
            data[h] = {k: np.array([float(t[k]) for t in rr]) for k in cols}
            np.testing.assert_array_equal(data[h]["r"], radii)
        for count in range(3):
            for removed in combinations(hosts, count):
                kept = [h for h in hosts if h not in removed]
                label = dict(n=n, pool=pool, dropped="+".join(removed) or "none",
                             excluded=count, size=len(kept))
                errors = {k: [] for k in models}
                for target in kept:
                    other = [h for h in kept if h != target]
                    assert set(other).isdisjoint((*removed, target))
                    total = np.array([data[h]["speed"]**2 * convert for h in other])
                    dm = total - np.array([data[h]["bar"] for h in other])
                    v = data[target]
                    hybrid = np.sqrt((v["bar"] + geometric(dm))/convert)
                    mean = np.sqrt(geometric(total)/convert)
                    forecast = dict(hybrid=slope(hybrid), mean_total=slope(mean),
                                    Q=slope(v["Q"]), empirical=slope(v["empirical"]), flat=0.)
                    beta = slope(v["speed"])
                    if not count:
                        np.testing.assert_allclose(hybrid, v["predicted"], rtol=2.e-13, atol=0.)
                        np.testing.assert_allclose([beta, *list(forecast.values())[:-1]],
                                                   [float(ref[target][k]) for k in
                                                    ("beta","predicted","mean_total","Q","empirical")],
                                                   rtol=0., atol=3.e-13)
                    details.append(dict(**label, host=target, donors="+".join(other), beta=beta, **forecast))
                    for k in models:
                        errors[k].append(forecast[k]-beta)
                row = dict(**label, **{k: rms(errors[k]) for k in models})
                if not count:
                    baseline = {t["model"]: float(t["beta_rms"]) for t in subset(scores, n, pool)}
                    for k in models:
                        np.testing.assert_allclose(row[k], baseline[k], rtol=0., atol=3.e-13)
                summary.append(row)
save("deletions", summary)
save("forecasts", details)

# Keep the gas and the projected circular injections separate. Give each
# galaxy equal weight after taking the median absolute error across views.
host_scores, view_scores = [], []
predictions = ("hybrid", "mean_total", "Q")
assert len(angles) == len({tuple(t[k] for k in ("host","n","beam","angle")) for t in angles}) == 384
for n in (512, 256, 384):
    for beam in (1, 2):
        for cut in ("all", "strict", "regular", "loose"):
            base = dict(n=n, beam=beam, selection=cut)
            expected = {t["host"]: int(t["valid"]) for t in rates
                        if all(t[k] == str(v) for k, v in base.items())}
            for truth in ("total", "gas"):
                by_host, by_angle = [], []
                for h in all_hosts:
                    views = [t for t in angles if t["host"] == h and int(t["n"]) == n and
                             int(t["beam"]) == beam and int(t["valid"]) and (cut=="all" or int(t[cut]))]
                    assert len(views) == expected[h]
                    if not views:
                        continue
                    ae = np.array([[abs(float(t[k])-float(t[truth])) for k in predictions] for t in views])
                    assert np.isfinite(ae).all()
                    med = np.median(ae, axis=0)
                    host_scores.append(dict(**base, truth=truth, host=h, views=len(views),
                                            **dict(zip(predictions, med)),
                                            gas_offset=np.median([abs(float(t["bias"])) for t in views])))
                    by_host.append(med)
                    by_angle.extend(ae)
                if not by_host:
                    view_scores.append(dict(**base, truth=truth, hosts=0, views=0))
                    continue
                H, A = np.array(by_host), np.array(by_angle)
                view_scores.append(dict(**base, truth=truth, hosts=len(H), views=len(A),
                                        **dict(zip(predictions, H.mean(axis=0))),
                                        beats_mean_hosts=int(sum(H[:,0] < H[:,1])),
                                        beats_Q_hosts=int(sum(H[:,0] < H[:,2])),
                                        beats_mean_views=int(sum(A[:,0] < A[:,1])),
                                        beats_Q_views=int(sum(A[:,0] < A[:,2]))))
save("projected", view_scores)
save("galaxies", host_scores)

# Resolve velocity offsets from radial changes, without fitting a scale.
rotation = read("rotation")
keys = ("gas", "total", "hybrid", "mean_total", "Q")
lookup = {(r["host"],int(r["angle"]),int(r["beam"])):r for r in angles if int(r["n"])==512}
tracks, offsets = {}, []
for ident, row in lookup.items():
    if not int(row["valid"]):
        continue
    h, angle, beam = ident
    series = [r for r in rotation if (r["host"],int(r["angle"]),int(r["beam"])) == ident]
    np.testing.assert_array_equal([float(r["r"]) for r in series], radii)
    assert all(int(r["usable"]) for r in series)
    tracks[ident] = v = {k:np.array([float(r[k]) for r in series]) for k in keys}
    for k in keys:
        np.testing.assert_allclose(slope(v[k]),float(row[k]),atol=2.e-13,rtol=0.)
    for k in keys[1:]:
        d = v[k]-v["gas"]
        shape = d-d.mean()
        np.testing.assert_allclose(rms(d)**2, d.mean()**2 + rms(shape)**2, rtol=1.e-13)
        offsets.append(dict(host=h, angle=angle, beam=beam, regular=row["regular"], model=k,
                            offset=d.mean(), speed_rms=rms(d), shape_rms=rms(shape),
                            delta_beta=slope(v[k])-slope(v["gas"])))
save("speeds", offsets)
accepted = {key:v for key,v in tracks.items() if int(lookup[key]["regular"])}
speed_summary = []
for beam in (1,2):
    for h in sorted({key[0] for key in accepted if key[2]==beam}):
        for k in keys[1:]:
            views = [t for t in offsets if t["host"]==h and t["beam"]==beam and t["model"]==k and int(t["regular"])]
            speed_summary.append(dict(beam=beam,host=h,model=k,views=len(views),**{
                col:np.median([t[col] for t in views]) for col in ("offset","speed_rms","shape_rms","delta_beta")}))
save("speed_summary", speed_summary)
counts = []
for n in (512,256,384):
    for pool in ("all","core"):
        for count in (1,2):
            rr = [t for t in subset(summary,n,pool) if t["excluded"]==count]
            counts.append(dict(n=n,pool=pool,excluded=count,trials=len(rr),**{
                "hybrid_beats_"+k:sum(t["hybrid"]<t[k] for t in rr) for k in models[1:]}))
save("sensitivity",counts)

fine = subset(results, 512, "all")
deletes = subset(summary, 512, "all")
f = {t["host"]: t for t in fine}
g = {t["dropped"]: t for t in deletes if t["excluded"] <= 1}
style = {"hybrid": ("#0072B2", "o", "Baryons + other haloes"),
         "mean_total": ("#00865b", "s", "Mean total field"),
         "Q": ("#c34304", "^", "QUMOND")}
plt.rcParams.update({"font.size":10, "legend.fontsize":10, "axes.spines.top":True,
                     "pdf.fonttype":42, "xtick.direction":"in", "ytick.direction":"in"})
fig, (a,b) = plt.subplots(1, 2, figsize=(8.2, 5.65), sharey=True, gridspec_kw={"wspace":0})
y = np.arange(8)
for ax, title in zip((a,b), ("(a)  Slope in each galaxy", "(b)  Error after excluding each galaxy")):
    ax.set_ylim(7.65, -3.65)
    ax.text(.045, .955, title, weight="bold", transform=ax.transAxes)
    ax.set_yticks(y, all_hosts)
    for i in (0, 2, 4, 6):
        ax.axhspan(i-.5, i+.5, color="#f1f4f8", lw=0)
    ax.tick_params(axis="y", left=False)
a.hlines(y, [float(f[h]["low"]) for h in all_hosts], [float(f[h]["high"]) for h in all_hosts],
         lw=2.5, color="#adb6c1", label="Single-halo range")
a.scatter([float(f[h]["beta"]) for h in all_hosts], y, color="black", marker="|", s=155, lw=2,
          label="FIRE-2 total", zorder=4)
for k, delta in zip(predictions, (-.19, 0, .19)):
    color, marker, name = style[k]
    field = "predicted" if k == "hybrid" else k
    a.scatter([float(f[h][field]) for h in all_hosts], y+delta, color=color, marker=marker, s=30, zorder=5)
    b.scatter([g[h][k] for h in all_hosts], y+delta, color=color, marker=marker, s=30, label=name)
a.legend(loc="upper left", bbox_to_anchor=(.015,.925), frameon=False)
b.legend(loc="upper left", bbox_to_anchor=(.015,.925), frameon=False)
a.set_xlim(-.11,.62)
a.set_xticks(np.arange(-.1,.55,.1))
b.set_xlim(0.,.239)
a.set_xlabel(r"$\beta = d\log V_{\rm c}/d\log R$")
b.set_xlabel(r"RMS error in $\beta$")
fig.subplots_adjust(left=.089, right=.975, top=.976, bottom=.11)
fig.savefig("slopes.pdf")
fig.savefig("slopes.png", dpi=145)

# Unscaled velocities. Preserve all azimuths and use their median only
# to draw lines. The gas band is the full range, not a confidence interval.
chosen = sorted({h for h,angle,beam in accepted if beam == 2})
assert len(chosen)==3
fig, axes = plt.subplots(1,3,figsize=(9,4.3),sharey=True,gridspec_kw={"wspace":0})
lines = {"gas":("#202020","-","Gas"),"total":("#767676","--","FIRE-2 circular"),
         "hybrid":("#0072B2","-","Baryons + other haloes"),
         "mean_total":("#00865b",":","Mean total field"),"Q":("#c34304","-.","QUMOND")}
for ax, h in zip(axes,chosen):
    vv = [v for (host,angle,beam),v in accepted.items() if host==h and beam==2]
    for k,(color,ls,label) in lines.items():
        values = np.stack([v[k] for v in vv])
        ax.plot(radii,np.median(values,axis=0),color=color,ls=ls,lw=1.9,
                marker="o" if k=="gas" else None,ms=3.4,label=label)
        if k=="gas" and len(vv)>1:
            ax.fill_between(radii,values.min(axis=0),values.max(axis=0),color=color,alpha=.15,lw=0)
    ax.text(.06,.92,f"{h}   ({len(vv)} "+("views)" if len(vv)>1 else "view)"),transform=ax.transAxes)
    ax.set_xlim(7.08,9.92)
    ax.set_xticks([7.5,8.,8.5,9.,9.5])
    ax.tick_params(top=True,right=True)
    ax.set_xlabel(r"$R$ (kpc)")
axes[0].set_ylabel(r"$V$ (km s$^{-1}$)")
axes[0].set_ylim(39,134)
axes[0].legend(loc="upper left",bbox_to_anchor=(.006,.88),frameon=False,handlelength=1.6)
fig.subplots_adjust(left=.089,right=.984,top=.974,bottom=.14)
fig.savefig("projected.pdf")
fig.savefig("projected.png",dpi=140)
print("FIRE_DONOR_TEST_VERIFIED")
