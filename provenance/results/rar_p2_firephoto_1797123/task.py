"""How much can a beam-convolved neutral gas map tell us about the projected rotation of m11b?"""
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


force = [t for t in read("extended") if t["halo"] == "m11b" and int(t["n"]) == 512]
radii = np.arange(161)/8
np.testing.assert_allclose(radii[1:], [float(t["radius"]) for t in force])
speeds = np.array([np.sqrt(radii*np.array([0.]+[float(t[k]) for t in force])/SI)
                   for k in ("total", "Q")])
old = read("projected")
catalog = read("comparisons")
checks = [t for t in read("force_checks") if t["halo"] == "m11b"]
valid = np.array([int(t["keep"]) for t in checks], bool)
np.testing.assert_allclose([float(t["R"]) for t in checks], np.arange(.75, 10.5, .5))


def rms(x):
    return np.sqrt(np.mean(x*x))


def angles(brightness, x, y, sigma, aperture):
    # Fixed dynamical centre. The beam correction is exact for untruncated second moments.
    w = brightness*(x*x+y*y <= aperture**2)
    w = w/w.sum()
    ab = np.sum(w*x*y)
    matrix = np.array([[np.sum(w*x*x), ab], [ab, np.sum(w*y*y)]])-np.eye(2)*sigma**2
    eig, axes = np.linalg.eigh(matrix)
    assert eig[0] > 0
    pa = (np.rad2deg(np.arctan2(*axes[::-1, 1]))+90)%180-90
    return np.rad2deg(np.arccos(np.sqrt(eig[0]/eig[1]))), pa


def disc(x, y, inc, pa):
    i, p = np.deg2rad([inc, pa])
    u = np.cos(p)*x+np.sin(p)*y
    v = (-np.sin(p)*x+np.cos(p)*y)/np.cos(i)
    radius = np.hypot(u, v)
    return radius, np.sin(i)*u/np.maximum(radius, 1.e-12)


def recover(observed, blur, steps=(5, 20)):
    # Richardson-Lucy iteration with finite-field flux normalization.
    norm = blur(np.ones_like(observed))
    src = observed.copy()
    floor = observed.max()*1.e-14
    for k in range(1, max(steps)+1):
        src *= blur(observed/np.maximum(blur(src), floor))/norm
        if k in steps:
            assert np.all(src >= 0)
            np.testing.assert_allclose((src*norm).sum(), observed.sum(), rtol=1.e-7)
            yield ("rl"+str(k), src.copy())


def ringfit(radius, f, moments):
    sel = (radius >= .5) & (radius < 10.5)
    bins = np.floor(2*radius[sel]).astype(int)-1
    weight = f[sel]

    def add(a):
        return np.bincount(bins, weights=a, minlength=20)

    mass = moments[0][sel]
    den = add(mass*weight**2)
    assert den.min() > 0
    velocity = np.array([add(a[sel]*weight)/den for a in moments[1:]])
    total = add(mass)
    side = add(mass*(weight > 0))/total
    use = (total >= .01*total.sum()) & (side >= .2) & (side <= .8)
    return velocity, use


def forward(source, blur, radius, f):
    curves = [np.interp(radius, radii, curve)*f for curve in speeds]
    return np.stack([blur(source), *(blur(source*v) for v in curves)])


def analyse(bright, moment, source, deg, beam, dx):
    n = len(bright)
    x = ((np.arange(n)-(n-1)/2)*dx)[:, None]
    y = x.T
    sigma = beam/2.354820045

    def blur(im):
        return gaussian_filter(im, sigma/dx, mode="constant", truncate=4.)

    flux = [("known", source), ("map", bright), *recover(bright, blur)]
    geom = {"known": (60., 0.), "ap10": angles(bright, x, y, sigma, 10.),
            "ap15": angles(bright, x, y, sigma, 15.), "all": angles(bright, x, y, sigma, 40.),
            "inc55": (55., 0.), "inc65": (65., 0.), "pa-5": (60., -5.), "pa+5": (60., 5.)}
    # Same sky footprint across all model scores as a check on changing annuli.
    fixed = (x*x+y*y < 9.5**2) & (bright > .01*bright.max())
    geometry, results = [], []
    for name, (i, pa) in geom.items():
        radius, f = disc(x, y, i, pa)
        obs, use = ringfit(radius, f, [bright, moment])
        common = use & valid
        assert common.sum() >= 5
        if name == "known":
            def select(t):
                return (t["halo"], int(t["angle"]), float(t["pixel"]), float(t["beam"])) == ("m11b", deg, dx, beam)
            prev = [t for t in old if select(t)]
            np.testing.assert_allclose([float(t["fit"]) for t in prev], obs[0], atol=1.e-8, rtol=0)
            np.testing.assert_array_equal(use, [int(t["covered"]) for t in prev])
            entry, = [t for t in catalog if select(t)]
            assert common.sum() == int(entry["rings"]) and int(entry["direction"]) == 1
        tags = dict(angle=deg, beam=beam, pixel=dx, geometry=name, inc=i, pa=pa, rings=int(common.sum()))
        geometry.append(tags)
        for source_kind, model in flux:
            if source_kind != "rl20" and name not in ("known", "ap10", "ap15", "all"):
                continue
            pred = forward(model, blur, radius, f)
            recovered, _ = ringfit(radius, f, pred)
            residual = np.sqrt(np.mean((obs[:, common]-recovered[:, common])**2, axis=1))
            # Pixel comparisons weight the centroid residual by the observed flux once.
            data = moment[fixed]/bright[fixed]
            model_v = pred[1:, fixed]/pred[0, fixed]
            sky = np.sqrt(np.average((data-model_v)**2, weights=bright[fixed], axis=1))
            assert np.isfinite([residual, sky]).all()
            results.append(dict(**tags, light=source_kind,
                                brightness=rms(pred[0]-bright)/rms(bright),
                                extrapolated=(model*(radius > 20.)*(x*x+y*y <= 12.**2)).sum()/model.sum(),
                                total=residual[0], Q=residual[1], gap=residual[1]-residual[0],
                                sky_total=sky[0], sky_Q=sky[1], sky_gap=sky[1]-sky[0]))
    return geometry, results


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
    def plane(a):
        return np.bincount(ix*n+iy, weights=w*a, minlength=n*n).reshape(n, n)

    src = plane(1.)
    row, view, saved = [], [], {}
    for beam in (1., 2.):
        def blur(im):
            return gaussian_filter(im, beam/(2.354820045*dx), mode="constant", truncate=4.)
        bright, moment = blur(src), blur(plane(native))
        a, b = analyse(bright, moment, src, deg, beam, dx)
        row.extend(a)
        view.extend(b)
        if dx == .1:
            saved["view_%d_%d" % (deg, beam)] = np.stack([bright, moment])
    return row, view, saved


def main():
    # An axisymmetric oblique Gaussian should yield the input angles after correction.
    x = np.arange(-15., 15., .1)[:, None]
    for p in (-22., 0., 31.):
        R, _ = disc(x, x.T, 60., p)
        im = gaussian_filter(np.exp(-.5*(R/2.)**2), 5., mode="constant")
        np.testing.assert_allclose(angles(im, x, x.T, .5, 30.), (60., p), atol=.02)
    with np.load("m11b_native.npz", allow_pickle=False) as src:
        gas = src["gas"]
    out, rows, saved = [], [], {}
    args = [(gas, a, .1) for a in range(0, 360, 45)]+[(gas, a, .05) for a in (45, 225)]
    with ThreadPoolExecutor(max_workers=4) as pool:
        for geometry, view, maps in pool.map(project_gas, args):
            rows.extend(geometry)
            out.extend(view)
            saved.update(maps)
            print(geometry[0]["angle"], geometry[0]["pixel"], flush=True)
    write("geometry", rows)
    write("views", out)
    assert len(saved) == 16
    np.savez_compressed("maps.npz", **saved)
    summary = []
    for key in sorted(set((v["beam"], v["geometry"], v["light"]) for v in out)):
        group = [v for v in out if v["pixel"] == .1 and (v["beam"], v["geometry"], v["light"]) == key]
        assert len(group) == 8
        summary.append(dict(beam=key[0], geometry=key[1], light=key[2],
                            near_Q=sum(t["gap"] < 0 for t in group), sky_Q=sum(t["sky_gap"] < 0 for t in group),
                            min_gap=min(t["gap"] for t in group), max_outer=max(t["extrapolated"] for t in group),
                            **{k: np.median([t[k] for t in group])
                               for k in ("inc", "pa", "brightness", "total", "Q", "gap", "sky_gap")}))
    write("summary", summary)
    print("FIRE_PHOTOMETRY_VERIFIED")


if __name__ == "__main__":
    main()
