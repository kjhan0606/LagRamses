"""Decompose the fixed m11c and m11v rotation contrasts in velocity and acceleration space."""
import csv
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, ".")
from native import SI, frame, unit, write
from regular import measure


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


radii = np.arange(.75, 10.5, .5)
ix = np.searchsorted(radii, [7.75, 8.25, 9.75, 10.25])
ri = np.array([0, 0, 1])
ro = np.array([2, 3, 3])
ell = np.log10(radii[ix[ro]]/radii[ix[ri]])
component = ("azimuthal", "radial", "vertical")
law = ("total", "Q", "gas")


def evaluate(v):
    assert v.shape[-1] == 4 and np.min(v) > 0
    d = 2*np.log10(v[..., ro]/v[..., ri])-ell
    slope = d@ell/(ell@ell)
    return d, slope


def rms(x):
    return np.sqrt(np.mean(x*x))


def project(args):
    host, angle, dx, gas, normal, profile, prior, previous = args
    deg, inc = np.deg2rad([angle, 60])
    c, s = np.cos(inc), np.sin(inc)
    e = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    X = np.cos(deg)*e+np.sin(deg)*np.cross(normal, e)
    Y = np.cross(normal, X)
    p, v = gas[:, :3], gas[:, 4:7]
    u, y, z = p@X, p@Y, p@normal
    w = gas[:, 3]*gas[:, 7]
    r = np.hypot(u, y)
    ct, st = u/np.maximum(r, 1.e-12), y/np.maximum(r, 1.e-12)
    vx, vy = v@X, v@Y
    total, q = [s*ct*np.interp(r, profile[0], f) for f in profile[1:]]
    los = v@(s*Y+c*normal)
    parts = np.stack([s*ct*(ct*vy-st*vx)-total, s*st*(ct*vx+st*vy), c*(v@normal)])
    np.testing.assert_allclose(total+parts.sum(axis=0), los, rtol=0, atol=1.e-9)
    n = round(44/dx)
    ii, jj = [np.floor(t/dx+n/2).astype(int) for t in (u, p@(c*Y-s*normal))]
    assert min(ii.min(), jj.min()) >= 0 and max(ii.max(), jj.max()) < n
    def image(t):
        return np.bincount(ii*n+jj, weights=w*t, minlength=n*n).reshape(n, n)
    images = np.stack([image(t) for t in (1., los, total, q, *parts)])
    axis = (np.arange(n)-(n-1)/2)*dx
    R = np.hypot(axis[:, None], axis[None, :]/c)
    sel = (R >= .5) & (R < 10.5)
    bins = np.floor(2*R[sel]).astype(int)-1
    f = s*(axis[:, None]/R)[sel]

    def add(vals):
        return np.bincount(bins, weights=vals, minlength=20)

    detail, views, masks, zones = [], [], [], []
    beams = (0., .5, 1., 1.5, 2.) if dx == .1 else (1., 2.)
    for beam in beams:
        tag = dict(host=host, angle=angle, dx=dx, beam=beam)
        def blur(arr):
            return gaussian_filter(arr, (0., beam/(2.354820045*dx), beam/(2.354820045*dx)),
                                   mode="constant", truncate=4.) if beam else arr
        flux, full, lc, qc, dp, dr, dz = blur(images)[:, sel]
        info, _, _, use, speeds, _ = measure(bins, f, flux, full, lc+dp)
        assert info["direction"] == 1
        den = add(flux*f*f)
        fit = np.array([add(t*f)/den for t in (lc, qc, full, dp, dr, dz)])
        np.testing.assert_allclose(fit[2], speeds, atol=1.e-10)
        np.testing.assert_allclose(fit[0]+fit[3:].sum(axis=0), speeds, atol=1.e-9, rtol=0)
        assert use[ix].all() and fit[:3, ix].min() > 0
        L, Q, g = fit[:3, ix]
        delta = fit[3:, ix]
        d, slope = evaluate(np.array([L, Q, g]))
        if dx == .1 and beam in (1., 2.):
            old = prior[angle, beam]
            assert int(old["regular"]) == info["regular"]
            np.testing.assert_allclose(info["residual"], float(old["residual"]), atol=1.e-10)
            for k, name in enumerate(law):
                ref = previous[angle, beam, name]
                np.testing.assert_allclose([*d[k], slope[k]], [float(ref[x]) for x in
                                           ("first", "second", "third", "slope")], rtol=0, atol=1.e-10)
        # Exact integral of d log10 V/dV along the line from total circular to native speed.
        factor = np.divide(np.log1p((g-L)/L), g-L, out=1./L, where=g != L)*(2/np.log(10.))
        def effects(dv):
            shift = dv*factor
            return (shift[..., ro]-shift[..., ri])@ell/(ell@ell)
        effects_all = effects(delta)
        np.testing.assert_allclose(effects_all.sum(), slope[2]-slope[0], atol=1.e-10, rtol=0)
        views.append(dict(**tag, residual=info["residual"], regular=info["regular"],
                          total=slope[0], Q=slope[1], gas=slope[2],
                          gap_total=rms(d[2]-d[0]), gap_Q=rms(d[2]-d[1]),
                          **dict(zip(component, effects_all))))
        for i, rad in enumerate(radii[ix]):
            detail.append(dict(**tag, radius=rad, total=L[i], Q=Q[i], gas=g[i],
                               **dict(zip(component, delta[:, i]))))
        for bit in range(8):
            use_component = [(bit >> j)&1 for j in range(3)]
            mock = L+np.array(use_component)@delta
            valid = mock.min() > 0
            record = dict(**tag, **dict(zip(component, use_component)), positive=int(valid),
                          slope="", err_total="", err_Q="")
            if valid:
                dm, m = evaluate(mock)
                record.update(slope=m, err_total=rms(dm-d[0]), err_Q=rms(dm-d[1]))
            masks.append(record)
        if host != "m11c" or angle != 45:
            continue
        # Back-project the four ring estimators through the symmetric Gaussian.
        kernels = np.zeros((4, n, n))
        kernels[:, sel] = (bins[None, :] == ix[:, None])*f[None, :]/den[ix, None]
        coeff = blur(kernels)[:, ii, jj]*w
        np.testing.assert_allclose(coeff@parts.T, delta.T, atol=1.e-9, rtol=0)
        np.testing.assert_allclose(coeff@total, L, atol=1.e-9, rtol=0)
        pieces = []
        for region, select in (("inner", r<7), ("annulus", (r>=7)&(r<10.5)), ("outer", r>=10.5)):
            for high in (0, 1):
                keep = select & ((np.abs(z)>1.) == high)
                sub = effects((coeff[:, keep]@parts[:, keep].T).T)
                pieces.append(sub)
                zones.append(dict(**tag, zone=region, high=high, total_shift=sub.sum(),
                                  **dict(zip(component, sub))))
        np.testing.assert_allclose(np.sum(pieces, axis=0), effects_all, rtol=0, atol=1.e-10)
    print(host, angle, dx, flush=True)
    return detail, views, masks, zones


tables = [[], [], [], []]
for host in ("m11c", "m11v"):
    with np.load(host+".npz", allow_pickle=False) as f:
        gas = f["gas"]
    force = [r for r in read(host+"_fields") if r["n"] == "512"]
    r = np.r_[0., [float(t["R"]) for t in force]]
    np.testing.assert_array_equal(r, np.arange(161)/8)
    curves = [np.sqrt(r*np.r_[0., [float(t[name]) for t in force]]/SI) for name in law[:2]]
    prior = {(int(row["angle"]), float(row["beam"])): row for row in read(host+"_velocity")}
    previous = {(int(row["angle"]), float(row["beam"]), row["source"]): row
                for row in read(host+"_vectors") if row["n"]=="512" and row["angle"]!="-1"}
    normal = frame(gas, 10.)
    tasks = [(host, angle, .1, gas, normal, [r, *curves], prior, previous) for angle in range(0, 360, 45)]
    if host == "m11c":
        tasks.append((host, 45, .05, gas, normal, [r, *curves], prior, previous))
    with ThreadPoolExecutor(max_workers=3) as pool:
        for rows in pool.map(project, tasks):
            for out, values in zip(tables, rows):
                out.extend(values)
assert list(map(len, tables)) == [328, 82, 656, 42]
for name, rows in zip(("rings", "slopes", "subsets", "zones"), tables):
    write(name, rows)
print("FIRE_MOTION_VERIFIED")
