"""Noise and shared-ring covariance of within-galaxy acceleration differences for m11b."""
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.path.insert(0, ".")
from observation import (x, y, dx, n, read, write, trials, snrs, line_scale, speeds, radii,
                         kernel, disc, inclination, controls, valid)

selected = [(float(r["a"]), float(r["b"])) for r in read("candidates")
            if r["halo"] == "m11b" and float(r["limit"]) <= .03]
assert len(selected) == 8 and len(set(selected)) == 8
a, b = np.array(selected).T
ring = np.arange(.75, 10.5, .5)
ia, ib = np.searchsorted(ring, [a, b])
np.testing.assert_array_equal([ring[ia], ring[ib]], [a, b])
assert np.all(b-a >= 2.)
reference = {(int(t["beam"]), int(t["angle"]), int(t["trial"]), int(t["snr"])): t for t in read("trials")}
assert len(reference) == 2*8*trials*len(snrs)


def measure(flux, moments, blur, geom, ref=None):
    R, f = disc(x, y, *geom)
    sel = (R >= .5) & (R < 10.5)
    bins = np.floor(2*R[sel]).astype(int)-1
    h = f[sel]

    def add(values):
        return np.bincount(bins, weights=values, minlength=len(ring))

    def weighted(ims, light, use):
        den = add(light[sel]*h*h)
        arr = np.full((len(ims), len(ring)), np.nan)
        for j, im in enumerate(ims):
            arr[j, use] = add(im[sel]*h)[use]/den[use]
        return arr

    w = flux[sel]
    mass, side = add(w), add(w*(h > 0.))
    use = valid & (mass >= .01*mass.sum()) & (side >= .2*mass) & (side <= .8*mass) & (add(w*h*h)>0.)
    if mass.sum() <= 0 or use.sum() < 5:
        return None
    src = np.maximum(0., flux)
    predicted = [blur(src*f*np.interp(R, radii, speed)) for speed in speeds]
    fit = weighted(moments, flux, use)
    model = weighted(predicted, blur(src), use)
    if ref:
        residual = fit[:, None, use]-model[None, :, use]
        diff = np.diff(np.sqrt(np.mean(residual**2, axis=2)), axis=1)[:, 0]
        np.testing.assert_allclose(diff, [float(ref[k]) for k in ("gas", "L", "Q")], atol=1.e-8)
    both = np.vstack([fit, model])
    vi, vo = both[:, ia], both[:, ib]
    accept = (vi > 0) & (vo > 0)
    ratio = np.divide(vo, vi, out=np.ones_like(vi), where=accept)
    return np.where(accept, 2*np.log10(ratio)+np.log10(a/b), np.nan)


def one(args):
    gas, angle, beam = args
    blur, norm, _ = kernel(beam)
    sigma = beam/2.354820045
    with np.load("maps.npz", allow_pickle=False) as src:
        bright, moment = src["view_%d_%d" % (angle, beam)]
    signals = controls(gas, angle, beam, bright, moment, blur)
    base = inclination(bright, sigma)
    clean = measure(bright, signals, blur, base)
    result = np.full((len(snrs), trials, 5, len(a)), np.nan)
    rng = np.random.default_rng(401900+angle+1000*beam)
    for j in range(trials):
        z, t = blur(rng.standard_normal((2, n, n)))/norm
        for k, snr in enumerate(snrs):
            ref = reference[beam, angle, j, snr]
            if ref["status"] != "ok":
                continue
            error = bright.max()/snr
            flux, data = bright+error*z, signals+line_scale*error*t
            g = inclination(flux, sigma)
            np.testing.assert_allclose(g, [float(ref["inc"]), float(ref["pa"])], atol=1.e-10)
            result[k, j] = measure(flux, data, blur, g, ref)
    print(angle, beam, flush=True)
    return result, clean


def metrics(data, obs):
    val = data[:, obs]
    l, q = data[:, 3], data[:, 4]
    ok = np.isfinite(val+l+q)
    closer = np.abs(val-l) > np.abs(val-q)
    return dict(ok=int(ok.sum()), negative=int((ok & (val < 0)).sum()),
                near_Q=int((ok & closer).sum()), separate=int((ok & (q > l)).sum()),
                median=np.median(val[ok]) if ok.any() else "",
                lo=np.percentile(val[ok], 16) if ok.any() else "",
                hi=np.percentile(val[ok], 84) if ok.any() else "")


with np.load("m11b_native.npz", allow_pickle=False) as src:
    gas = src["gas"]
angles = list(range(0, 360, 45))
with ThreadPoolExecutor(max_workers=4) as pool:
    results = list(pool.map(one, [(gas, angle, beam) for beam in (1, 2) for angle in angles]))
cube = np.stack([row[0] for row in results]).reshape(2, 8, len(snrs), trials, 5, len(a))
base = np.stack([row[1] for row in results]).reshape(2, 8, 5, len(a))
np.savez_compressed("raw.npz", cube=cube, clean=base, inner=a, outer=b, snrs=snrs, angles=angles)
summary, byview, calibration = [], [], []
for j, beam in enumerate((1, 2)):
    for k, snr in enumerate(snrs):
        for i, (r1, r2) in enumerate(selected):
            tags = dict(beam=beam, snr=snr, a=r1, b=r2)
            for m, source in enumerate(("gas", "L", "Q")):
                for idx, angle in enumerate(angles):
                    view = cube[j, idx, k, :, :, i]
                    byview.append(dict(**tags, angle=angle, source=source, n=trials,
                                       clean=base[j, idx, m, i], **metrics(view, m)))
                all_views = cube[j, :, k, :, :, i].reshape(-1, 5)
                summary.append(dict(**tags, source=source, n=len(all_views), **metrics(all_views, m)))
        for subset, mask in (("inner", a < 5.), ("outer", a >= 5.), ("all", a > 0)):
            # The pairs share rings. Compare their joint RMS once per trial without
            # multiplying probabilities or treating individual pairs as replicates.
            sample = cube[j, :, k].reshape(-1, 5, len(a))[:, :, mask]
            for m, source in enumerate(("gas", "L", "Q")):
                use = np.isfinite(sample[:, [m, 3, 4]]).all(axis=(1, 2))
                v, l, q = sample[use][:, [m, 3, 4]].transpose(1, 0, 2)
                near = np.mean((v-l)**2, axis=1) > np.mean((v-q)**2, axis=1)
                calibration.append(dict(beam=beam, snr=snr, subset=subset, source=source, n=len(use),
                                        ok=use.sum(), near_Q=near.sum(),
                                        negative_all=np.sum((v < 0).all(axis=1))))
write("summary", summary)
write("byview", byview)
write("calibration", calibration)
print("PAIR_NOISE_VERIFIED")
