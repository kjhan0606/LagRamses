"""Use a thin disc inferred from the sky positions and compare with the known 3D gas geometry."""
import csv
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, ".")
from native import frame, unit, write, SI


def read(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


rings = read("rings")
old = read("projected")
catalog = read("comparisons")
checks = read("force_checks")
radii = np.arange(.75, 10.5, .5)
configs = {"fine": (512, 64, .25)}


def curves(halo, tag):
    rows = [t for t in rings if t["halo"] == halo and
            (int(t["n"]), float(t["L_kpc"]), float(t["filter_kpc"])) == configs[tag]]
    np.testing.assert_allclose([float(t["R_kpc"]) for t in rows], radii)
    forces = np.array([[float(t[k]) for t in rows] for k in ("g_total", "g_Q")])
    assert forces.min() > 0.
    return np.sqrt(radii*forces/SI)


def project_gas(case):
    gas, deg, dx = case
    label, inclination = "m11b", 60
    n = round(44/dx)
    coords = (np.arange(n)-(n-1)/2)*dx
    normal = frame(gas, 10.)
    pa, inc = np.deg2rad([deg, inclination])
    first = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    X = np.cos(pa)*first+np.sin(pa)*np.cross(normal, first)
    Y = np.cross(normal, X)
    c, s = np.cos(inc), np.sin(inc)
    xyz = gas[:, :3]
    u, v = xyz@X, xyz@Y
    R = np.hypot(u, v)
    y = xyz@(c*Y-s*normal)
    w = gas[:, 3]*gas[:, 7]
    native = gas[:, 4:7]@(s*Y+c*normal)
    ix, iy = [np.floor(x/dx+n/2).astype(int) for x in (u, y)]
    assert min(ix.min(), iy.min()) >= 0 and max(ix.max(), iy.max()) < n



    sky = np.hypot(coords[:, None], coords[None, :]/c)
    sel = (sky >= .5) & (sky < 10.5)
    bins = np.floor(2*sky[sel]).astype(int)-1
    f = s*(coords[:, None]/sky)[sel]
    def add(a):
        return np.bincount(bins, weights=a, minlength=len(radii))

    def plane(a):
        return np.bincount(ix*n+iy, weights=w*a, minlength=n*n).reshape(n, n)

    def velocity(radius, curve):
        return np.interp(radius, np.r_[0., radii], np.r_[0., curve])*s*u/np.maximum(radius, 1.e-12)

    intrinsic = curves(label, "fine")
    supported = np.array([int(t["keep"]) for t in checks if t["halo"] == label], dtype=bool)
    results, detail = [], []
    for mode, r in (("thin", np.hypot(u, y/c)), ("true3D", R)):
        src = np.stack([plane(a) for a in (1., native, velocity(r, intrinsic[0]), velocity(r, intrinsic[1]),
                                            ((r < radii[0]) | (r > radii[-1])).astype(float))])
        tracks = {}
        for beam in (0., 1., 2.):
            width = beam/(2.354820045*dx)
            conv = gaussian_filter(src, (0., width, width), mode="constant", truncate=4.) if beam else src
            mass, actual, mdl, alt, extra = conv[:, sel]
            den = add(mass*f*f)
            assert den.min() > 0
            def fit(a):
                return add(a*f)/den
            def match(t):
                return (t["halo"], int(t["angle"]), float(t["pixel"]), float(t["beam"])) == (label, deg, dx, beam)
            prev = [t for t in old if match(t)]
            entry, = [t for t in catalog if match(t)]
            np.testing.assert_allclose([float(t["R"]) for t in prev], radii)
            np.testing.assert_allclose([float(t["fit"]) for t in prev], fit(actual), rtol=0., atol=1.e-8)
            v = fit(actual)*int(entry["direction"])
            mask = np.array([int(t["covered"]) for t in prev], dtype=bool) & supported
            assert mask.sum() == int(entry["rings"]) and int(entry["usable"])
            models = np.stack([fit(mdl), fit(alt)])
            tracks[beam] = models
            for j in np.flatnonzero(mask):
                detail.append(dict(mode=mode, angle=deg, pixel=dx, beam=beam, R=radii[j], gas=v[j],
                                   L=models[0,j], Q=models[1,j], extrapolated=add(extra)[j]/add(mass)[j]))
            for model, prediction in (("intrinsic", intrinsic), ("unblurred", tracks[0.]), ("matched", models)):
                for band, subset in (("supported", mask), ("interior", mask & (radii >= 2.) & (radii < 8.))):
                    assert subset.sum() >= 5
                    t, q = np.sqrt(np.mean((prediction[:, subset]-v[subset])**2, axis=1))
                    if model == "intrinsic" and band == "supported":
                        np.testing.assert_allclose([t, q], [float(entry[k]) for k in ("total", "Q")], atol=1.e-8)
                    results.append(dict(mode=mode, angle=deg, pixel=dx, beam=beam, model=model,
                                        band=band, total=t, Q=q, gap=q-t, closer_Q=int(q<t),
                                        extrapolated=add(extra)[subset].sum()/add(mass)[subset].sum()))
    return results, detail


with np.load("m11b_native.npz", allow_pickle=False) as src:
    gas = src["gas"]
out, detail, summary = [], [], []
with ThreadPoolExecutor(max_workers=2) as pool:
    for rows, pts in pool.map(project_gas, [(gas, a, p) for a in range(0, 360, 45) for p in (.05, .1)]):
        out.extend(rows)
        detail.extend(pts)
keys = ("mode", "pixel", "beam", "model", "band")
for values in sorted({tuple(t[k] for k in keys) for t in out}):
    rows = [t for t in out if tuple(t[k] for k in keys) == values]
    assert len(rows) == 8
    summary.append(dict(**dict(zip(keys, values)), Q_count=sum(t["closer_Q"] for t in rows),
                        total=np.median([t["total"] for t in rows]), Q=np.median([t["Q"] for t in rows]),
                        min_gap=min(t["gap"] for t in rows), max_extrapolated=max(t["extrapolated"] for t in rows)))
write("summary", summary)
write("views", out)
write("rings_out", detail)
print("BEAM_GEOMETRY_VERIFIED")
