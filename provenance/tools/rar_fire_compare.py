"""Compare all velocity maps with both forces on matched rings per line of sight."""
import csv
from collections import defaultdict

import numpy as np

SI = 1.e6 / 3.0856775814913673e19
hosts = ("m11i", "m11e", "m11h", "m11d", "m11b")


def read(name):
    with open(name + ".csv") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name + ".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def key(r):
    return r["halo"], int(r["angle"]), float(r["pixel"]), float(r["beam"])


catalog = read("catalog")
maps = defaultdict(list)
for row in read("projected"):
    maps[key(row)].append(row)
assert len(set(map(key, catalog))) == len(catalog) == len(maps) == 240

grids = defaultdict(dict)
for row in read("new") + read("pilot"):
    g = grids[row["halo"], float(row["R_kpc"])]
    k = int(row["n"]), float(row["L_kpc"]), float(row["filter_kpc"])
    assert k not in g
    g[k] = row
forces = {}
checks = []
for (halo, radius), g in sorted(grids.items()):
    assert len(g) == 5 and halo in hosts
    fine = g[512, 64, .25]
    for r in g.values():
        assert r["neff"] == fine["neff"] and r["vphi"] == fine["vphi"]
    def acceleration(n, length):
        r = g[n, length, .25]
        return np.array([float(r["g_" + k]) for k in ("bar", "total", "Q")])

    high, mid, wide = acceleration(512, 64), acceleration(256, 64), acceleration(384, 96)
    assert np.isfinite([high, mid, wide]).all()
    inward = np.min([high, mid, wide]) > 0
    refinement = np.max(abs(mid / high - 1)) if inward else np.inf
    box = np.max(abs(wide / mid - 1)) if inward else np.inf
    neff = float(fine["neff"])
    keep = inward and max(refinement, box) < .05 and neff >= 100
    checks.append(dict(halo=halo, R=radius, neff=neff, inward=int(inward),
                       refinement=refinement, box=box, keep=int(keep),
                       gbar=high[0], gtotal=high[1], gQ=high[2]))
    if keep:
        forces[halo, radius] = np.sqrt(radius * high / SI)
write("force_checks", checks)


def rms(v):
    return np.sqrt(np.mean(v**2))


comparisons = []
for entry in catalog:
    halo, angle, pixel, beam = key(entry)
    rows = maps[key(entry)]
    assert sorted(float(r["R"]) for r in rows) == list(np.arange(.75, 10.5, .5))
    assert sum(int(r["covered"]) for r in rows) == int(entry["covered"])
    data = []
    for row in rows:
        location = (halo, float(row["R"]))
        if location in forces and int(row["covered"]):
            direction = int(entry["direction"])
            data.append([direction * float(row["fit"]), direction * float(row["azimuthal"]),
                         *forces[location]])
    keep = len(data) >= 5
    stats = dict(total="", Q="", gap="", closer_Q="", nonaz="", separation="", az_total="", az_Q="",
                 positive="", speed_bias="", log_gas_total="", log_Q_total="")
    if keep:
        vel, az, bar, total, q = np.array(data).T
        t, m = rms(vel - total), rms(vel - q)
        stats.update(total=t, Q=m, gap=m-t, closer_Q=int(m < t),
                     nonaz=rms(vel - az), separation=rms(q - total),
                     az_total=rms(az - total), az_Q=rms(az - q),
                     positive=int((vel > 0).sum()), speed_bias=np.median(vel - total),
                     log_Q_total=np.median(2 * np.log10(q / total)))
        # Supplementary acceleration diagnostic only when all fitted signs agree.
        if np.all(vel > 0):
            stats["log_gas_total"] = np.median(2 * np.log10(vel / total))
        assert abs(m - t) <= stats["separation"] + 1.e-8
    comparisons.append(dict(**entry, rings=len(data), usable=int(keep), **stats))
write("comparisons", comparisons)

# Repeat the summary by galaxy. Never pool projections as independent galaxies.
summary = []
for halo in hosts:
    for pixel in (.05, .1):
        for beam in (1., 0., 2.):
            group = [r for r in comparisons if key(r)[0] == halo and key(r)[2:] == (pixel, beam)]
            assert sorted(key(r)[1] for r in group) == list(range(0, 360, 45))
            for sample in ("all", "regular", "irregular", "strict", "loose"):
                selected = [r for r in group if sample == "all" or
                            (not int(r["regular"]) if sample == "irregular" else int(r[sample]))]
                usable = [r for r in selected if r["usable"]]
                out = dict(halo=halo, pixel=pixel, beam=beam, sample=sample, views=len(selected),
                           usable=len(usable), closer_Q=sum(r["closer_Q"] for r in usable))
                for name in ("rings", "residual", "coherence", "total", "Q", "gap",
                             "nonaz", "separation", "az_total", "az_Q", "speed_bias", "log_Q_total"):
                    values = [float(r[name]) for r in usable]
                    out[name] = np.median(values) if values else ""
                signed = [r["log_gas_total"] for r in usable if r["log_gas_total"] != ""]
                out["all_positive_views"] = len(signed)
                out["log_gas_total"] = np.median(signed) if signed else ""
                for k in ("gap", "residual", "total"):
                    a = [float(r[k]) for r in usable]
                    out[k + "_min"] = min(a) if a else ""
                    out[k + "_max"] = max(a) if a else ""
                summary.append(out)
                if pixel == .05 and beam == 1 and sample in ("all", "regular"):
                    print(halo, sample, len(selected), len(usable), out["closer_Q"],
                          out["total"], out["Q"], out["residual"])
write("summary", summary)
# Static diagnostic. The only regular system at the primary resolution
# must have the same radial support at every azimuth for this display.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

primary = [r for r in comparisons if key(r)[2:] == (.05, 1.)]
regular = {r["halo"] for r in primary if int(r["regular"])}
assert regular == {"m11b"}
fig, (left, right) = plt.subplots(1, 2, figsize=(8.2, 3.55))
fig.subplots_adjust(left=.092, bottom=.17, right=.978, top=.97, wspace=.32)
plt.rcParams["pdf.fonttype"] = 42
colors = dict(m11i="#006993", m11e="#b04f1b", m11h="#9160b8", m11d="#707171", m11b="#00835c")
for halo, marker in zip(hosts, ["o", "s", "^", "D", "P"]):
    rows = [r for r in primary if r["halo"] == halo and r["usable"]]
    left.scatter([float(r["residual"]) for r in rows], [r["total"] for r in rows],
                 label=halo, c=colors[halo], s=30, marker=marker, alpha=.88, edgecolors="white", linewidths=.35)
top = left.get_ylim()[1]
left.set(xscale="log", xlim=(.045, 7.), ylim=(0, top * 1.34),
         xlabel="Relative velocity residual", ylabel=r"RMS vs total gravity (km s$^{-1}$)")
left.axvline(.2, lw=1., ls=":", color=".3", zorder=-2)
left.legend(loc="upper left", ncol=3, fontsize=10, columnspacing=.5, handletextpad=.1, frameon=False)
vel = []
for r in primary:
    if r["halo"] == "m11b":
        values = {float(t["R"]): int(r["direction"]) * float(t["fit"]) for t in maps[key(r)]
                  if int(t["covered"]) and ("m11b", float(t["R"])) in forces}
        vel.append([values.get(x, np.nan) for x in np.arange(.75, 10.5, .5)])
rad = np.arange(.75, 10.5, .5)
vel = np.array(vel)
_, t, q = np.array([forces.get(("m11b", x), [np.nan]*3) for x in rad]).T
assert (np.isfinite(vel) == np.isfinite(t)).all()
right.plot(rad, t, color="#24558b", lw=1.8, label="Total")
right.plot(rad, q, color="#bf5418", ls="--", lw=1.8, label="QUMOND")
right.fill_between(rad, vel.min(axis=0), vel.max(axis=0), color=colors["m11b"], alpha=.23)
right.plot(rad, np.median(vel, axis=0), "o-", markersize=3.3, lw=1.1, color=colors["m11b"], label="Gas")
right.set(xlim=(.2, 10.8), ylim=(0, 1.37 * right.get_ylim()[1]), xlabel="Radius (kpc)",
          ylabel=r"Speed (km s$^{-1}$)")
right.legend(loc="upper left", ncol=3, fontsize=10, columnspacing=.9, handlelength=1.4,
             handletextpad=.3, frameon=False)
right.text(.95, .065, "m11b", transform=right.transAxes, ha="right", fontsize=10, weight="bold")
for ax in (left, right):
    ax.tick_params(direction="in", top=True, right=True, which="both")
    ax.grid(axis="y", color=".9", lw=.5)
    ax.set_axisbelow(True)
fig.savefig("kinematics.pdf")
fig.savefig("kinematics.png", dpi=160)
print("FIRE_COMPARISON_VERIFIED")
