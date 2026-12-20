"""Separate the mean of the local response from the QUMOND field on two images."""
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

from rar_outer_speed import (angles, conversion, deposit, field, G, geometries, grids,
                             kernels, native, read, write)


def excess(mag, law):
    # Accelerations inside the solver are in (km/s)^2/kpc.
    y = np.maximum(mag / native.A0, 1e-30)
    if law == "simple":
        return 0.5 * (np.sqrt(1 + 4 / y) - 1)
    if law == "exp":
        return 1 / np.expm1(np.sqrt(y))
    assert law == "linear"
    return 1.7


def faces(phi, dx):
    """Divergence of (nu-1) grad(phi) with one shared flux per face."""
    n = len(phi)
    out = {key: np.zeros_like(phi) for key in ("simple", "exp", "linear")}
    assert n % 8 == 0
    yz = np.arange(-1, n + 1) % n
    for j in range(0, n, 8):
        tile = phi[np.ix_(np.arange(j-1, j+9) % n, yz, yz)]
        for axis in range(3):
            def at(side, along=None, delta=0):
                idx = [slice(1, -1)] * 3
                idx[axis] = slice(1, None) if side else slice(None, -1)
                if along is not None:
                    idx[along] = slice(2, None) if delta == 1 else slice(None, -2)
                return tile[tuple(idx)]

            normal = (at(1) - at(0)) / dx
            square = normal**2
            for b in range(3):
                if b != axis:
                    tang = ((at(1, b, 1) - at(1, b, -1)) +
                            (at(0, b, 1) - at(0, b, -1))) / (4 * dx)
                    square += tang**2
            magnitude = np.sqrt(square)
            for key in out:
                out[key][j:j+8] += np.diff(normal * excess(magnitude, key), axis=axis) / dx
    for a in out.values():
        assert abs(a.sum()) < 1e-11 * np.abs(a).sum()
    return out


def check_faces():
    dx = 0.31
    p = np.random.default_rng(51054897).normal(size=(24, 24, 24)) * 1000
    result = faces(p, dx)
    grad = np.stack([(np.roll(p, -1, k) - np.roll(p, 1, k))/(2*dx) for k in range(3)])
    for key in result:
        div = np.zeros_like(p)
        for k in range(3):
            f = (grad + np.roll(grad, -1, axis=k+1))/2
            f[k] = (np.roll(p, -1, k) - p)/dx
            flux = f[k] * excess(np.linalg.norm(f, axis=0), key)
            div += (flux - np.roll(flux, 1, k))/dx
        np.testing.assert_allclose(result[key], div, rtol=2e-12, atol=1e-9)
    np.testing.assert_allclose(native.poisson(result["linear"], dx), 1.7*(p-p.mean()),
                               atol=1e-9, rtol=1e-12)
    print("FACE_TESTS_PASSED", flush=True)


def solve(n, box, planes, heights, r):
    dx = box/n
    vertical = np.abs(np.arange(n)-(n-1)/2) - .5
    rho = np.zeros((n, n, n))
    for image, h in zip(planes, heights, strict=True):
        weights = 0.5 * np.exp(-vertical*dx/h) * (-np.expm1(-dx/h))
        rho += image[:, :, None] * weights
    np.testing.assert_allclose(rho.sum(), sum(p.sum() for p in planes), rtol=1e-10)
    rho *= 4*np.pi*G/dx**3
    phi = native.poisson(rho, dx)
    del rho
    theta = np.arange(512)*2*np.pi/512
    dirs = np.column_stack([np.cos(theta), np.sin(theta), np.zeros(512)])
    pts = (r[:, None, None]*dirs).reshape(-1, 3)

    def vector(p):
        return native.field_at(p, dx, pts).reshape(len(r), 512, 3)

    g = vector(phi)
    inward = -np.sum(g*dirs, axis=-1)
    mean = inward.mean(axis=1)
    assert mean.min() > 0
    baryons = mean*conversion
    mat = kernels(n, box, heights)
    expected = sum(field(plane, mat[:, :, i], 1/dx, r)[0] for i, plane in enumerate(planes))
    np.testing.assert_allclose(baryons, expected, atol=1e-21, rtol=2e-9)
    ans = {}
    for law in ("simple", "exp"):
        ans["ring", law] = excess(mean, law)*baryons
        ans["vector", law] = (excess(np.linalg.norm(g, axis=-1), law)*inward).mean(axis=1)*conversion

    def inward_extra(rhs):
        extra = vector(native.poisson(rhs, dx))
        return -(extra*dirs).sum(axis=-1).mean(axis=1)*conversion

    ans["original", "simple"] = inward_extra(native.phantom(phi, dx))
    sources = faces(phi, dx)
    del phi
    np.testing.assert_allclose(inward_extra(sources.pop("linear")), 1.7*baryons,
                               rtol=1e-9, atol=1e-21)
    for law in ("simple", "exp"):
        ans["face", law] = inward_extra(sources.pop(law))
    return baryons, ans


def main(index):
    name = ["NGC5105", "NGC4897"][index // 2]
    heights = (0.30, [0.20, 0.65][index % 2])
    galaxy, frame, D, sm, hm, r, phase, pairs, win, sx, hx, scale = next(
        row for row in geometries() if row[:2] == (name, "HI"))
    a, b = pairs[0]
    ids = np.searchsorted(angles, [a, b])
    np.testing.assert_array_equal(angles[ids], [a, b])
    weights = np.stack([w for w, _ in win[0]])
    rad = np.r_[0., angles]
    response = weights @ np.array([np.interp(phase, rad, np.r_[0., f]) for f in np.eye(len(angles))]).T
    ref = read(Path("baseline.csv"))
    earlier = read(Path("oldgrid.csv"))
    old = np.load("old.npz", allow_pickle=False)
    table, curves = [], []
    for ml, gas in ((0.5, 1.), (0.3, 1.2)):
        for n, box in grids:
            planes = [deposit(xy*scale, m, n, box) for xy, m in ((sx, sm*ml/.5), (hx, hm*gas))]
            baryons, ans = solve(n, box, planes, heights, r)
            meta = dict(galaxy=galaxy, D=D, inner=a, outer=b, hg=heights[1], ml=ml,
                        gas=gas, n=n, box=box)
            full = baryons + ans["original", "simple"]
            if heights[1] == .20 and ml == .5:
                baseline = [t for t in ref if t["galaxy"] == name and t["frame"] == frame and int(t["n"]) == n]
                np.testing.assert_array_equal([float(t["arc"]) for t in baseline], angles)
                for k, data in (("bar", baryons), ("Q", full)):
                    np.testing.assert_allclose(data, [float(t[k]) for t in baseline], rtol=1e-9, atol=1e-21)
                ans["NFW", "halo"] = np.array([float(t["NFW"]) for t in baseline]) - baryons
            if heights[1] == .20 and ml == .3 and name == "NGC5105":
                row, = (t for t in earlier if t["frame"] == frame and int(t["n"]) == n and
                        float(t["gas"]) == gas and t["model"] == "Q")
                for k, data in (("vb2", baryons), ("vq2", full)):
                    np.testing.assert_allclose(data, old[k+row["case"]]*conversion/r, rtol=1e-9, atol=1e-21)
                np.testing.assert_allclose(response, old["HI"][[0, -1]], rtol=1e-9, atol=1e-13)
            for (method, law), add in ans.items():
                total = baryons + add
                assert total.min() > 0 and add[ids].min() > 0
                speed = np.sqrt(total*r/conversion)
                aim = response @ speed
                def constant(c):
                    return response @ np.sqrt((baryons+c*1e-11)*r/conversion)
                c = brentq(lambda v: constant(v)[0]-aim[0], 0, 100)
                np.testing.assert_allclose(constant(c)[0], aim[0], atol=1e-8, rtol=0)
                row = dict(**meta, method=method, law=law)
                i, o = add[ids]
                table.append(dict(**row, g_in=i, g_out=o, delta=o-i, percent=100*(o/i-1),
                                  speed_in=aim[0], speed_out=aim[1], constant_g=c*1e-11,
                                  outer_gap=aim[1]-constant(c)[1]))
                for j, arc in enumerate(angles):
                    curves.append(dict(**row, arc=arc, r=r[j], bar=baryons[j], extra=add[j],
                                       total=total[j], speed=speed[j]))
            print(meta, flush=True)
    assert len(table) == (45 if heights[1] == .20 else 42)
    write("pairs_out", table)
    write("curves", curves)
    print("OUTER_NONLOCAL_VERIFIED")


if __name__ == "__main__":
    check_faces()
    main(int(sys.argv[1]))
