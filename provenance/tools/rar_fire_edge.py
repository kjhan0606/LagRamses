"""Compare the same ring pairs and sightlines as the mass aperture changes."""
import csv
from collections import defaultdict

import numpy as np

SI = 1.e6 / 3.0856775814913673e19
fields = ("bar", "scalar", "vector", "Q", "total")


def read(s):
    with open(s+".csv") as f:
        return list(csv.DictReader(f))


def save(s, rows):
    with open(s+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def key(r):
    return int(r["angle"]), float(r["beam"]), float(r["pixel"])


def contrast(x, y, a, b):
    return 2*np.log10(y/x) + np.log10(a/b)


def margin(inner, outer, a, b, target):
    ratio = np.sqrt(b/a)*10**(target/2)
    return abs(outer-ratio*inner)/(1+ratio)


curves = defaultdict(list)
for job in ("inner", "halo", "refine"):
    for r in read(job):
        curves[int(r["n"]), int(r["box"]), int(r["cut"])].append(r)
assert len(curves) == 12
with np.load("response.npz", allow_pickle=False) as data:
    radius, nodes = data["radii"], data["nodes"]
    matrices = {key(r): mat for r, mat in zip(read("index"), data["matrices"], strict=True)
                if r["halo"] == "m11b"}
assert len(matrices) == 48
idx = {r: i for i, r in enumerate(radius)}
speeds = {(key(r), float(r["radius"])): float(r["fit"]) for r in read("rings") if r["halo"] == "m11b"}
old = {(key(r), float(r["a"]), float(r["b"])): r for r in read("differences")
       if r["halo"] == "m11b" and float(r["limit"]) <= .03}
pairs = sorted({(a,b) for k,a,b in old})
assert len(pairs) == 8 and len(old) == 48*8
outer = [(a,b) for a,b in pairs if a >= 7.75]
assert len(outer) == 3
profiles, samples, summary = [], [], []
for cfg, rows in sorted(curves.items()):
    n, box, cut = cfg
    info = dict(n=n, box=box, dx=box/n, cut=cut)
    np.testing.assert_array_equal(nodes[1:], [float(t["radius"]) for t in rows])
    g = np.array([[float(t[k]) for k in fields] for t in rows])
    assert np.min(g) > 0
    v = np.vstack([np.zeros(len(fields)), np.sqrt(nodes[1:,None] * g / SI)])
    projected = {k: m @ v for k, m in matrices.items()}
    for a, b in pairs:
        label = dict(**info, a=a, b=b)
        raw = dict(zip(fields, np.log10(g[int(8*b)-1] / g[int(8*a)-1]), strict=True))
        profiles.append(dict(**label, **raw))
        subset = []
        for k, values in projected.items():
            ang, beam, pixel = k
            assert min(values[idx[a]].min(), values[idx[b]].min()) > 0
            diff = dict(zip(fields, contrast(values[idx[a]], values[idx[b]], a, b), strict=True))
            vi, vo = speeds[k,a], speeds[k,b]
            gas = contrast(vi, vo, a, b)
            prior = old[k,a,b]
            np.testing.assert_allclose(gas, float(prior["gas"]), atol=1.e-10)
            if cfg == (384, 96, 20):
                np.testing.assert_allclose([diff["total"], diff["Q"]],
                                           [float(prior["wide_total"]), float(prior["wide_Q"])],
                                           atol=1.e-9, rtol=0)
            closer = abs(gas-diff["total"]) < abs(gas-diff["Q"])
            row = dict(**label, angle=ang, beam=beam, pixel=pixel, gas=gas, **diff,
                       total_closer=int(closer), order_margin=margin(vi, vo, a, b, (diff["Q"]+diff["total"])/2))
            samples.append(row)
            subset.append(row)
        primary = [t for t in subset if t["beam"] == 1. and t["pixel"] == .05]
        assert len(primary) == 8
        out = dict(**label, bar=raw["bar"], equal=int(abs(raw["bar"]) <= .03),
                   total_closer=sum(t["total_closer"] for t in subset),
                   min_margin=min(t["order_margin"] for t in subset))
        for field in ("gas","scalar","vector","Q","total"):
            out[field] = np.median([t[field] for t in primary])
            out[field+"_min"] = min(t[field] for t in subset)
            out[field+"_max"] = max(t[field] for t in subset)
        summary.append(out)
save("intrinsic", profiles)
save("projected", samples)
save("summary", summary)

# Change just the aperture, mesh spacing, or box size at a time.
def find(case, a, b):
    n, size, cut = case
    return [r for r in samples if (r["n"],r["box"],r["cut"],r["a"],r["b"]) == (n,size,cut,a,b)]


changes = []
cases = [
    ("inner_mass", (512,128,20), (512,128,50)),
    ("full_mass", (512,256,20), (512,256,114)),
    ("full_mass_finer", (640,256,20), (640,256,114)),
    ("outer_mass", (512,256,50), (512,256,114)),
    ("outermost_mass", (512,256,80), (512,256,114)),
    ("box_inner", (384,96,20), (512,128,20)),
    ("box_halo", (512,256,114), (640,320,114)),
    ("spacing", (512,256,114), (640,256,114)),
]
for name, c0, c1 in cases:
    for a,b in pairs:
        base, alt = find(c0,a,b), find(c1,a,b)
        assert len(base) == 48 and list(map(key,base)) == list(map(key,alt))
        item = dict(test=name, a=a, b=b)
        for field in fields:
            shifts = np.array([y[field]-x[field] for x,y in zip(base,alt,strict=True)])
            item[field+"_max_change"] = np.max(abs(shifts))
        changes.append(item)
    group = [r for r in changes if r["test"] == name and (r["a"],r["b"]) in outer]
    print(name, "max outer shifts", *(max(t[k+"_max_change"] for t in group) for k in ("Q","total")))
save("changes", changes)
for a,b in outer:
    s = [t for t in summary if (t["a"],t["b"]) == (a,b)]
    print(a,b,"bar",max(abs(t["bar"]) for t in s),"Q min",min(t["Q_min"] for t in s),
          "total max",max(t["total_max"] for t in s),"closest",sum(t["total_closer"] for t in s))
print("FIRE_EDGE_VERIFIED")
