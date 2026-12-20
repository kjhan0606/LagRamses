"""Test convergence of the projected rotation contrasts on the existing five force grids."""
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
old = [t for t in read("components") if t["mask"] == "full"]
metrics = [t for t in read("metrics") if t["mask"] == "full"]
radii = np.arange(.75, 10.5, .5)
x = radii[2:-2]
dx = .05
n = round(44/dx)
coords = (np.arange(n)-(n-1)/2)*dx
configs = {"fine": (512, 64, .25), "middle": (256, 64, .25), "coarse": (128, 64, .25),
           "wide": (384, 96, .25), "bare": (256, 64, 0.)}
comparisons = {"resolution": ("middle", "fine"), "coarsening": ("coarse", "middle"),
               "volume": ("wide", "middle"), "filter": ("bare", "middle")}


def curves(halo, tag):
    rows = [t for t in rings if t["halo"] == halo and
            (int(t["n"]), float(t["L_kpc"]), float(t["filter_kpc"])) == configs[tag]]
    np.testing.assert_allclose([float(t["R_kpc"]) for t in rows], radii)
    forces = np.array([[float(t[k]) for t in rows] for k in ("g_total", "g_Q")])
    assert forces.min() > 0.
    return np.sqrt(radii*forces/SI)


def project_gas(case):
    label, gas, deg, inclination = case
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


    def circular(curve):
        return np.interp(R, np.r_[0., radii], np.r_[0., curve])*s*u/np.maximum(R, 1.e-12)

    def map2d(a):
        return np.bincount(ix*n+iy, weights=w*a, minlength=n*n).reshape(n, n)

    def blur(a):
        return gaussian_filter(map2d(a), 1./(2.354820045*dx), mode="constant", truncate=4.)

    sky = np.hypot(coords[:, None], coords[None, :]/c)
    sel = (sky >= 1.5) & (sky < 9.5)
    bins = np.floor(2*sky[sel]).astype(int)-3
    f = s*(coords[:, None]/sky)[sel]

    def add(a):
        return np.bincount(bins, weights=a, minlength=len(x))

    den = add(blur(1.)[sel]*f*f)
    assert den.min() > 0
    def fit(a):
        return add(blur(a)[sel]*f)/den

    def match(t):
        return (t["halo"], int(t["inc"]), int(t["az"])) == (label, inclination, deg)

    prev = [t for t in old if match(t)]
    values = {k: np.array([float(t[k]) for t in prev]) for k in ("gas", "L", "Q", "R")}
    np.testing.assert_allclose(values["R"], x)
    v = fit(native)
    np.testing.assert_allclose(v, values["gas"], rtol=0, atol=1.e-8)
    models = {tag: np.stack([fit(circular(a)) for a in curves(label, tag)]) for tag in configs}
    np.testing.assert_allclose(models["fine"], [values["L"], values["Q"]], rtol=0, atol=1.e-8)
    rows = []
    for name, op in operators.items():
        expected, = [t for t in metrics if match(t) and t["mode"] == name]
        data = op@v
        def quantities(tag):
            l, q = models[tag]@op.T
            return l, q, q-l, rms(data-l)**2-rms(data-q)**2
        np.testing.assert_allclose(quantities("fine")[3], float(expected["gap"]), atol=1.e-7)
        for comparison, (new, ref) in comparisons.items():
            l, q, d, gap = quantities(ref)
            a, b, e, changed = quantities(new)
            rows.append(dict(halo=label, az=deg, inc=inclination, mode=name, test=comparison,
                             separation=rms(d), change=rms(d-e), fraction=rms(d-e)/rms(d),
                             L=rms(l-a), Q=rms(q-b), cosine=d@e/np.linalg.norm(d)/np.linalg.norm(e),
                             flip=int((gap > 0) != (changed > 0)), near_Q=int(gap > 0)))
    return rows


basis = np.stack([np.ones_like(x), x-x.mean()], axis=1)
orth = np.linalg.qr(basis)[0]
project = orth@orth.T
identity = np.eye(len(x))
np.testing.assert_allclose(project@project, project, atol=1.e-12)
operators = {"all": identity, "linear": project, "residual": identity-project}
for j in (2, 4):
    op = identity[j:-j]-.5*(identity[:-2*j]+identity[2*j:])
    np.testing.assert_allclose(op@basis, 0., atol=1.e-12)
    operators["local"+str(j//2)] = op


def rms(y):
    return np.sqrt(np.mean(y*y))



out, summary = [], []
for label in ("m11i", "m11e"):
    gas = np.load(label+"_native.npz", allow_pickle=False)["gas"]
    args = [(label, gas, deg, inc) for inc in (40, 60, 75) for deg in range(0, 360, 45)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        for records in pool.map(project_gas, args):
            out.extend(records)
    for name in operators:
        for comparison in comparisons:
            sel = [r for r in out if (r["halo"], r["mode"], r["test"]) == (label, name, comparison)]
            assert len(sel) == 24
            summary.append(dict(halo=label, mode=name, test=comparison,
                                flips=sum(t["flip"] for t in sel), max_fraction=max(t["fraction"] for t in sel),
                                **{k: np.median([t[k] for t in sel])
                                   for k in ("separation", "change", "fraction", "L", "Q", "cosine")}))
    print(label, flush=True)
write("grid", out)
write("summary", summary)
print("SHAPE_GRID_VERIFIED")
