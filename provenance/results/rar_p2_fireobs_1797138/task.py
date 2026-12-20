"""Conditional sensitivity of m11b fits to noise in the first two unnormalised line moments."""
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.fft import rfft2, irfft2
from scipy.ndimage import gaussian_filter

sys.path.insert(0, ".")
from photo import disc, speeds, radii, read, valid
from native import write, frame, unit

n, dx = 440, .1
x = ((np.arange(n)-(n-1)/2)*dx)[:, None]
y = x.T
aperture = x*x+y*y <= 15.**2
coords = np.arange(-100., 101., 5.)
assert coords.sum() == 0.
line_scale = np.sqrt(np.mean(coords**2))
trials = 128
snrs = (10, 30, 100)
labels = ("gas", "L", "Q")
reference = read("views")


def kernel(beam):
    a = beam/(2.354820045*dx)
    p = np.zeros((n, n))
    p[0, 0] = 1.
    point = gaussian_filter(p, a, mode="wrap", truncate=4.)
    response = rfft2(point)
    def blur(arr):
        return irfft2(rfft2(arr)*response)
    norm = np.linalg.norm(point)
    corr = (point*np.roll(point, round(beam/dx), axis=1)).sum()/norm**2
    np.testing.assert_allclose(corr, .25, atol=.001)
    return blur, norm, corr


def inclination(obs, sigma):
    # Use signed moment zero, including negative sky pixels, for both moments of position.
    w = obs*aperture
    if w.sum() <= 0.:
        return None
    w /= w.sum()
    ab = np.sum(w*x*y)
    cov = np.array([[np.sum(w*x*x), ab], [ab, np.sum(w*y*y)]])-np.eye(2)*sigma**2
    eig, axes = np.linalg.eigh(cov)
    if eig[0] <= 0.:
        return None
    pa = (np.rad2deg(np.arctan2(*axes[::-1, 1]))+90)%180-90
    return np.rad2deg(np.arccos(np.sqrt(eig[0]/eig[1]))), pa


def fit(obs, moment, blur, geometry):
    # Keep the original projected coverage cuts. No per-pixel division by noisy flux.
    R, f = disc(x, y, *geometry)
    sel = (R >= .5) & (R < 10.5)
    bins = np.floor(2*R[sel]).astype(int)-1
    F = f[sel]

    def add(a):
        return np.bincount(bins, weights=a, minlength=20)

    mass = obs[sel]
    total = add(mass)
    side = add(mass*(F > 0.))
    den = add(mass*F**2)
    keep = valid & (total >= .01*total.sum()) & (side >= .2*total) & (side <= .8*total) & (den > 0.)
    if total.sum() <= 0 or keep.sum() < 5:
        return None
    v = np.stack([add(m[sel]*F)[keep]/den[keep] for m in moment])
    # Noisy map proxy for unresolved brightness. Clip only for this positive model.
    src = np.maximum(obs, 0.)
    mod_den = add(blur(src)[sel]*F**2)[keep]
    if mod_den.min() <= 0.:
        return None
    pred = []
    for speed in speeds:
        mod = blur(src*f*np.interp(R, radii, speed))
        pred.append(add(mod[sel]*F)[keep]/mod_den)
    err = np.sqrt(np.mean((v[:, None, :]-np.stack(pred)[None, :, :])**2, axis=2))
    assert np.isfinite(err).all()
    return keep.sum(), err[:, 1]-err[:, 0]


def controls(gas, deg, beam, bright, moment, blur):
    label, inclination = "m11b", 60
    normal = frame(gas, 10.)
    pa, inc = np.deg2rad([deg, inclination])
    first = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    X = np.cos(pa)*first+np.sin(pa)*np.cross(normal, first)
    Y = np.cross(normal, X)
    c, s = np.cos(inc), np.sin(inc)
    xyz = gas[:, :3]
    u, v = xyz@X, xyz@Y
    R = np.hypot(u, v)
    sky_y = xyz@(c*Y-s*normal)
    w = gas[:, 3]*gas[:, 7]
    native = gas[:, 4:7]@(s*Y+c*normal)
    ix, iy = [np.floor(x/dx+n/2).astype(int) for x in (u, sky_y)]
    assert min(ix.min(), iy.min()) >= 0 and max(ix.max(), iy.max()) < n
    def plane(a):
        return np.bincount(ix*n+iy, weights=w*a, minlength=n*n).reshape(n, n)


    # The largest supported sky aperture is more than four sigma from the map edge.
    center = x*x+y*y < 11.**2
    for k, prev in ((1., bright), (native, moment)):
        arr = blur(plane(k))
        np.testing.assert_allclose(arr[center], prev[center], atol=np.max(abs(prev))*1.e-10)
    # Same gas tracers, true three-dimensional cylindrical radii, circular velocities.
    return np.stack([moment, *(blur(plane(s*u*np.interp(R, radii, curve)/np.maximum(R, 1.e-12)))
                                for curve in speeds)])


def one(args):
    gas, angle, beam = args
    blur, norm, corr = kernel(beam)
    sigma = beam/2.354820045
    with np.load("maps.npz", allow_pickle=False) as src:
        bright, moment = src["view_%d_%d" % (angle, beam)]
    signals = controls(gas, angle, beam, bright, moment, blur)
    base = inclination(bright, sigma)
    size, ref = fit(bright, signals, blur, base)
    check, = [r for r in reference if (float(r["angle"]), float(r["pixel"]), float(r["beam"]),
              r["geometry"], r["light"]) == (angle, dx, beam, "ap15", "map")]
    np.testing.assert_allclose([*base, ref[0]], [float(check[k]) for k in ("inc", "pa", "gap")], atol=1.e-7)
    assert size == int(check["rings"])
    seed = 401900+angle+1000*beam
    random = np.random.default_rng(seed)
    rows = []
    for j in range(trials):
        # Independent white channel errors, beam-correlated on the sky. A symmetric window
        # makes integrated flux and unnormalised first-moment errors independent Gaussian fields.
        zero, first = blur(random.standard_normal((2, n, n)))/norm
        for snr in snrs:
            noise = bright.max()/snr
            flux = bright+noise*zero
            data = signals+line_scale*noise*first
            g = inclination(flux, sigma)
            out = dict(angle=angle, beam=beam, seed=seed, trial=j, snr=snr, status="moment", inc="", pa="",
                       rings="", gas="", L="", Q="")
            if g is not None:
                out.update(inc=g[0], pa=g[1], status="geometry")
                if 20 <= g[0] <= 80:
                    result = fit(flux, data, blur, g)
                    out["status"] = "coverage"
                    if result is not None:
                        count, gaps = result
                        out.update(rings=count, status="ok", **dict(zip(labels, gaps)))
            rows.append(out)
    print(angle, beam, flush=True)
    return rows, dict(angle=angle, beam=beam, inc=base[0], pa=base[1], rings=size, correlation=corr,
                      **dict(zip(labels, ref)))


with np.load("m11b_native.npz", allow_pickle=False) as src:
    gas = src["gas"]
output, checks, summary = [], [], []
with ThreadPoolExecutor(max_workers=4) as pool:
    for rows, control in pool.map(one, [(gas, a, b) for a in range(0, 360, 45) for b in (1, 2)]):
        checks.append(control)
        output.extend(rows)
for beam in (1, 2):
    for snr in snrs:
        sample = [t for t in output if t["beam"] == beam and t["snr"] == snr]
        assert len(sample) == trials*8
        for angle in [-1]+list(range(0, 360, 45)):
            use = [t for t in sample if angle < 0 or t["angle"] == angle]
            ok = [t for t in use if t["status"] == "ok"]
            row = dict(angle=angle, beam=beam, snr=snr, n=len(use), ok=len(ok),
                       median_inc=np.median([t["inc"] for t in ok]),
                       rms_inc=np.sqrt(np.mean([(t["inc"]-60.)**2 for t in ok])),
                       rms_pa=np.sqrt(np.mean([t["pa"]**2 for t in ok])))
            for label in labels:
                row[label+"_closer_Q"] = sum(t[label] < 0 for t in ok)
                row[label+"_median_gap"] = np.median([t[label] for t in ok])
            summary.append(row)
write("coeff", checks)
write("summary", summary)
write("trials", output)
print("FIRE_NOISE_VERIFIED")
