"""Map an arbitrary axisymmetric circular speed to observed ring coefficients.

The adjoint of the symmetric beam lets each annulus act directly on gas
elements. Store the linear map on a 125 pc radial grid for each projection.
"""
import csv
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, ".")
from native import frame, unit, write
from projection import project

nodes = np.arange(161) / 8
radii = .75 + np.arange(20) * .5
inc = np.pi / 3
c, s = np.cos(inc), np.sin(inc)
with open("projected.csv") as f:
    previous = {(r["halo"], int(r["angle"]), float(r["pixel"]), float(r["beam"]), float(r["R"])):
                [float(r["fit"]), float(r["azimuthal"]), float(r["fraction"]), float(r["side"])]
                for r in csv.DictReader(f)}
assert len(previous) == 4800


def adjoint(params):
    name, gas, normal, angle, pixel = params
    pa = np.deg2rad(angle)
    first = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    X = np.cos(pa)*first + np.sin(pa)*np.cross(normal, first)
    Y = np.cross(normal, X)
    pos, vel = gas[:, :3], gas[:, 4:7]
    u, v = pos @ X, pos @ Y
    R = np.hypot(u, v)
    assert np.all((R > 0) & (R <= nodes[-1]))
    sky = pos @ (c*Y - s*normal)
    w = gas[:, 3] * gas[:, 7]
    # Pixel indices relative to the sky origin, with zero on the pixel boundary.
    ix, iy = [np.floor(t / pixel + round(44 / pixel) / 2).astype(int) - round(44 / pixel) // 2
              for t in (u, sky)]
    vlos = vel @ (s*Y + c*normal)
    vphi = ((vel @ Y)*u - (vel @ X)*v) / R
    cosines = s*u/R
    lo = np.minimum(np.floor(8*R).astype(int), 159)
    frac = R*8 - lo
    by_beam = []
    for beam in (0., 1., 2.):
        sigma = beam / (2.354820045 * pixel)
        pad = int(4*sigma + .5)
        matrix = []
        replay = []
        for r0 in radii:
            # The stamp contains all pixels with nonzero truncated beam response.
            a = int(np.ceil((r0+.25) / pixel)) + pad
            b = int(np.ceil(c*(r0+.25) / pixel)) + pad
            x = (np.arange(-a, a)[:, None] + .5)*pixel
            y = (np.arange(-b, b)[None, :] + .5)*pixel
            sky_r = np.hypot(x, y/c)
            mask = ((sky_r >= r0-.25) & (sky_r < r0+.25)).astype(float)
            f = s*x/sky_r
            sel = (ix >= -a) & (ix < a) & (iy >= -b) & (iy < b) & (w > 0)
            at = (ix[sel] + a, iy[sel] + b)

            def back(field):
                if beam:
                    field = gaussian_filter(field, sigma, mode="constant", truncate=4.)
                return w[sel] * field[at]

            den = back(mask * f**2).sum()
            assert den > 0
            coeff = back(mask * f) / den
            circular = coeff * cosines[sel]
            bins = lo[sel]
            part = frac[sel]
            row = (np.bincount(bins, weights=circular*(1-part), minlength=len(nodes)) +
                   np.bincount(bins+1, weights=circular*part, minlength=len(nodes)))
            np.testing.assert_allclose(row.sum(), circular.sum(), atol=1.e-11)
            matrix.append(row)
            replay.append([coeff @ vlos[sel], circular @ vphi[sel]])
        old = np.array([previous[name, angle, pixel, beam, r] for r in radii])[:, :2]
        err = np.max(abs(old - replay))
        np.testing.assert_allclose(replay, old, atol=1.e-8, rtol=0)
        by_beam.append((beam, np.stack(matrix), err))

    # Independent forward projection of a curve with a localized peak.
    test_err = 0.
    if angle == 0:
        profile = 70*(1-np.exp(-nodes/2)) + 12*np.exp(-.5*((nodes-5.)/.45)**2)
        trial = gas.copy()
        tangent = (u[:, None]*Y - v[:, None]*X) / R[:, None]
        trial[:, 4:7] = tangent * np.interp(R, nodes, profile)[:, None]
        for (beam, mat, _), (other, full, _) in zip(by_beam, project(trial, normal, pa, inc, pixel), strict=True):
            assert beam == other
            test_err = max(test_err, np.max(abs(mat @ profile - full)))
        assert test_err < 1.e-8
    return [dict(halo=name, angle=angle, pixel=pixel, beam=beam, error=err,
                 forward_test=test_err if angle == 0 else "NA", response=mat)
            for beam, mat, err in by_beam]


metrics, matrices = [], []
for halo in ("m11b", "m11h", "m11d", "m11i", "m11e"):
    with np.load(halo + "_native.npz", allow_pickle=False) as src:
        gas = src["gas"]
    axis = frame(gas, 10.)
    args = [(halo, gas, axis, angle, pixel) for angle in range(0, 360, 45) for pixel in (.05, .1)]
    with ThreadPoolExecutor(max_workers=4) as pool:
        for group in pool.map(adjoint, args):
            for record in group:
                matrices.append(record.pop("response"))
                metrics.append(record)
    print(halo, "max replay error", max(r["error"] for r in metrics if r["halo"] == halo), flush=True)
assert np.shape(matrices) == (240, 20, 161)
write("index", metrics)
np.savez_compressed("response.npz", nodes=nodes, radii=radii, matrices=np.stack(matrices))
print("FIRE_RESPONSE_VERIFIED")
