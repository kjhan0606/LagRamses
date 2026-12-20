"""Host-balanced RAR errors and project out a free normalization per host."""
import csv
from itertools import combinations
import numpy as np


def read(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    with open(name+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


for name in ("radii", "pairs", "counts", "bounds", "shells"):
    assert [t for t in read(name) if "m11c" not in t.values()] == read("old_"+name), name

hosts = sorted({t["host"] for t in read("radii")})
grids = [512, 256, 384]
data = {}
for label in ["core", "m11q", "m11v", "m11c"]:
    for t in read(label):
        h = t.get("halo", label)
        r = float(t.get("radius", t.get("R")))
        data[h, r, int(t["n"])] = [float(t[k]) for k in ("bar", "total", "Q")]

offsets, residuals, matched, dispersion = [], [], [], []
for sample in ("full", "outer"):
    for grid in grids:
        points, err = {}, {}
        for h in hosts:
            radii = [float(t["r"]) for t in read("radii") if t["host"] == h and t["eligible"] == "1"
                     and (sample == "full" or float(t["r"]) > 7.)]
            assert len(radii) >= 3
            g = np.array([data[h, r, grid] for r in radii])
            emp = g[:, 0]/(-np.expm1(-np.sqrt(g[:, 0]/1.2e-10)))
            err[h] = np.log10(g[:, 1:]/emp[:, None])
            for r, e in zip(radii, err[h]):
                points[h, r] = e
                residuals.append(dict(sample=sample, grid=grid, host=h, r=r, total=e[0], Q=e[1]))
            for m, y in zip(["total", "Q"], err[h].T):
                offsets.append(dict(sample=sample, grid=grid, host=h, model=m, rings=len(y),
                                    mean=y.mean(), rms=np.sqrt((y*y).mean()), within=y.std()))
        for removed in ["none", "mhd"]+hosts:
            keep = [h for h in hosts if h != removed and not (removed == "mhd" and h in ("m11c", "m11v"))]
            for col, m in enumerate(["total", "Q"]):
                means = np.array([err[h][:, col].mean() for h in keep])
                within = np.mean([err[h][:, col].var() for h in keep])
                mse = np.mean([(err[h][:, col]**2).mean() for h in keep])
                np.testing.assert_allclose(mse, within+means.var()+means.mean()**2, atol=1.e-14)
                dispersion.append(dict(sample=sample, grid=grid, removed=removed, model=m,
                                       hosts=len(keep), mean=means.mean(), rms=np.sqrt(mse),
                                       between=means.std(), within=np.sqrt(within)))
        for removal in ["none", "mhd"]+hosts:
            for selection in ["best", "all"]:
                edges = []
                for a, b in combinations(hosts, 2):
                    if removal in (a, b) or (removal == "mhd" and {a, b} & {"m11c", "m11v"}):
                        continue
                    block = [t for t in read("pairs") if t["sample"] == sample and
                             t["first"] == a and t["second"] == b and (selection == "all" or t["rank"] == "1")]
                    for t in block:
                        v = points[b, float(t["r2"])]-points[a, float(t["r1"])]
                        edges.append((a, b, v, 1/len(block)))
                if not edges:
                    continue
                B = np.array([[int(h == b)-int(h == a) for h in hosts] for a, b, _, _ in edges])
                w = np.sqrt([e[3] for e in edges])
                y = np.array([e[2] for e in edges])
                C = B*w[:, None]
                z = y*w[:, None]
                beta, _, rank, _ = np.linalg.lstsq(C, z, rcond=1.e-12)
                res = z-C@beta
                np.testing.assert_allclose(C.T@res, 0., atol=1.e-10)
                for j, name in enumerate(["total", "Q"]):
                    matched.append(dict(sample=sample, grid=grid, removed=removal, selection=selection, model=name,
                                        host_pairs=round(w@w), rings=len(B), rank=rank, residual_dim=len(B)-rank,
                                        rms=np.linalg.norm(z[:, j])/np.linalg.norm(w),
                                        free=np.linalg.norm(res[:, j])/np.linalg.norm(w)))
write("offsets", offsets)
write("residuals", residuals)
write("dispersion", dispersion)
write("matched", matched)
print("POPULATION_VERIFIED")
