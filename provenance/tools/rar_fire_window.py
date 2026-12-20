"""Change radial coverage at fixed 7.5-10.5 kpc source support and known tracer."""
import csv
import sys

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.special import ndtr

sys.path.insert(0, ".")
from native import frame, unit, SI, write


def read(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


reference = {(t["host"], int(t["angle"]), int(t["beam"]), int(t["n"]), int(t["tilt"])): t
             for t in read("regions") if t["fit"] == "annulus"}
n, dx = 440, .1
ci, si = np.cos(np.pi/3), np.sin(np.pi/3)
pos = dx*(np.arange(n)-(n-1)/2)
x, y = np.meshgrid(pos, pos/ci, indexing="ij")
phi = np.arctan2(y, x)
bins = np.floor(2*np.hypot(x, y))
orders = [np.ones_like(x)]
for j in (1, 2, 3):
    orders.extend([np.cos(j*phi), np.sin(j*phi)])
# Start with the original four rings, fill the two missing rings and
# then add 1.5 kpc on each side. All covariance submatrices are nested.
indices = [15, 16, 19, 20, 17, 18, 12, 13, 14, 21, 22, 23]
weights = np.stack([h*(bins == i) for i in indices for h in orders])
point = np.zeros_like(x)
point[n//2, n//2] = 1.
unit_noise = np.linalg.norm(gaussian_filter(point, 1/(dx*2.354820045)))
noise = np.sqrt(np.mean(np.arange(-100., 101., 5.)**2))


def operator(beam):
    width = beam / (dx*2.354820045)
    a = gaussian_filter(weights, (0., width, width), mode="constant").reshape(len(weights), -1)
    # QR on the white grid avoids squaring the condition number. The
    # orthonormal columns span the observed moments for each prefix.
    q, r = np.linalg.qr(a.T, mode="reduced")
    assert np.linalg.cond(r) < 1.e7
    np.testing.assert_allclose(q.T @ q, np.eye(len(weights)), atol=1.e-10)
    return q


def distance(signal, columns):
    design = np.stack(columns, axis=1)
    design /= np.linalg.norm(design, axis=0)
    coef, _, rank, sv = np.linalg.lstsq(design, signal, rcond=None)
    assert rank == len(columns) and sv[0]/sv[-1] < 1.e8
    residual = signal - design @ coef
    np.testing.assert_allclose(residual @ design, 0, atol=1.e-7)
    return np.linalg.norm(residual)


kernels = {b: operator(b) for b in (1, 2)}
rows = []
for host in ("m11b", "m11q", "m11c", "m11v"):
    with np.load(host+".npz", allow_pickle=False) as inp:
        gas = inp["gas"]
    weight = gas[:, 3]*gas[:, 7]
    z = frame(gas, 10.)
    e = unit(np.cross(z, np.eye(3)[np.argmin(abs(z))]))
    table = read(host+"_fields")
    for angle in range(0, 360, 45):
        pa = np.deg2rad(angle)
        X = e*np.cos(pa)+np.cross(z, e)*np.sin(pa)
        Y = np.cross(z, X)
        u = gas[:, :3] @ X
        R = np.hypot(u, gas[:, :3] @ Y)
        i, j = [np.floor(v/dx+n/2).astype(int) for v in (u, gas[:, :3] @ (ci*Y-si*z))]
        proj = si*u/np.maximum(R, 1.e-12)
        def image(v):
            return np.bincount(n*i+j, weights=weight*v, minlength=n*n)
        flux = image(1.)
        peak = gaussian_filter(flux.reshape(n, n), 1/(dx*2.354820045), mode="constant").max()
        select = [R < 7.5, (R >= 7.5) & (R < 10.5), R >= 10.5]
        for grid in (512, 256, 384):
            tab = [t for t in table if int(t["n"]) == grid]
            rr = np.r_[0., [float(t["R"]) for t in tab]]
            np.testing.assert_array_equal(rr, np.arange(161)/8)
            v1, v2 = [np.interp(R, rr, np.sqrt(rr*np.r_[0., [float(t[k]) for t in tab]]/SI))
                      for k in ("total", "Q")]
            v = .5*(v1+v2)*proj
            tilt = v*np.log(np.maximum(R, 1.e-12)/9)
            diff = (v2-v1)*proj
            data = np.stack([flux]+[image(mask*a) for mask in select for a in (v, tilt, diff)])
            for beam, kernel in kernels.items():
                white = data @ kernel * (100*unit_noise/(peak*noise))
                for free in (0, 1):
                    prior = np.zeros(2)
                    for count in (4, 6, 12):
                        sysvel, a, b, d, mid, slope, delta, c, g, h = white[:, :7*count]
                        # Local alternative only. Exterior circular speeds coincide
                        # in the two injections when they are known exactly.
                        base = [sysvel, mid] + ([slope] if free else [])
                        known = distance(delta, base)
                        terms = [a, d, c, h]+([b, g] if free else [])
                        fitted = distance(delta, base+terms)
                        assert fitted <= known+1.e-8
                        assert np.all(np.array([known, fitted])+1.e-7 >= prior)
                        prior = np.array([known, fitted])
                        ref = reference[host, angle, beam, grid, free]
                        if count == 4:
                            np.testing.assert_allclose(fitted, float(ref["gap100"]), rtol=1.e-6, atol=1.e-8)
                        rows.append(dict(host=host, angle=angle, beam=beam, n=grid, regular=int(ref["regular"]),
                                         rings=count, tilt=free, known_gap=known, fit_gap=fitted,
                                         known_acc=ndtr(.5*known), fit_acc=ndtr(.5*fitted)))
    print(host, flush=True)
assert len(rows) == 1152
write("coverage", rows)
summary = []
for host in ("m11b", "m11q", "m11c", "m11v"):
    for beam in (1, 2):
        for free in (0, 1):
            for count in (4, 6, 12):
                data = [t for t in rows if t["host"] == host and t["beam"] == beam and
                        t["tilt"] == free and t["rings"] == count]
                def median(key, grid=512):
                    values = [t[key] for t in data if t["n"] == grid]
                    assert len(values) == 8
                    return np.median(values)
                summary.append(dict(host=host, beam=beam, tilt=free, rings=count,
                                    known=median("known_acc"), fitted=median("fit_acc"),
                                    middle=median("fit_acc", 256), wide=median("fit_acc", 384),
                                    best=max(t["known_acc"] for t in data),
                                    worst=min(t["fit_acc"] for t in data)))
write("bound", summary)
print("FIRE_WINDOW_VERIFIED")
