"""Detect acceleration changes at the preselected m11b annuli in mock maps."""
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr

sys.path.insert(0, ".")
import transfer as tr
from transfer import obs, write

hosts = [t for t in obs.read("census") if float(t["step"]) == .125 and float(t["last"]) == 14.75]
chosen, = [t for t in hosts if int(t["matches"])]
assert len(hosts) == 8 and chosen["host"] == tr.host == "m11b"
centres = np.array([float(chosen[key]) for key in ("best_a", "best_b")])
check = {(int(t["angle"]), int(t["beam"])): t for t in obs.read("selected")
         if (t["n"], t["box"], t["cut"]) == ("512", "64", "20")}
limits = {(int(t["beam"]), int(t["snr"])): (float(t["lo"]), float(t["hi"]))
          for t in obs.read("thresholds")}
with np.load("trials_out.npz", allow_pickle=False) as archive:
    geometry = archive["geom"]


def window(geom, blur, norm):
    r, f = obs.disc(obs.x, obs.y, *geom)
    old = (r >= .5) & (r < 10.5)
    ids = np.floor(2*r[old]).astype(int)-1
    h = f[old]
    ring = [(r >= a-.25) & (r < a+.25) for a in centres]
    full = (r >= .5) & (r < 15.)

    def valid(light):
        a = light[old]
        m, s, d = [np.bincount(ids, weights=v, minlength=20) for v in (a, a*(h>0), a*h*h)]
        use = tr.eligible & (m >= .01*m.sum()) & (s >= .2*m) & (s <= .8*m) & (d > 0)
        total = light[full].sum()
        if m.sum() <= 0 or use.sum() < 5 or total <= 0:
            return False
        for pick in ring:
            x, y = light[pick], f[pick]
            mass = x.sum()
            if mass < .01*total or not .2*mass <= x[y>0].sum() <= .8*mass or x@(y*y) <= 0:
                return False
        return True

    def matrix():
        w = np.array(ring)*f
        adj = blur(np.concatenate([w, w*f])).reshape(4, -1)
        gram = adj@adj.T/norm**2
        return w.reshape(2, -1), gram[:2,:2], gram[2:,2:]
    return valid, matrix, f, np.sqrt(r/9.)


def sample(key):
    bi, ai = key
    beam, angle = bi+1, 45*ai
    blur, norm, _ = obs.kernel(beam)
    flux, ims = tr.project(angle, beam, blur)
    valid, matrix, f, _ = window((60., 0.), blur, norm)
    ref = check[angle, beam]
    assert valid(flux) and int(ref["regular"]) and int(ref["support"])
    w = matrix()[0]
    v = (ims[:3].reshape(3, -1)@w.T)/(w@(f*flux).ravel())
    delta = np.diff(np.log10(v*v/centres), axis=1).ravel()
    np.testing.assert_allclose(delta, [float(ref[t]) for t in ("gas", "total", "Q")], atol=1.e-8, rtol=0)
    rng = np.random.default_rng(401900+angle+1000*beam)
    out = np.full((2, 128, 6, 2), np.nan)
    for j in range(128):
        z, t = blur(rng.standard_normal((2, obs.n, obs.n)))/norm
        for k, snr in enumerate((30, 100)):
            eps = flux.max()/snr
            light = flux+eps*z
            geom = obs.inclination(light, beam/2.354820045)
            ok = geom is not None and 20 <= geom[0] <= 80
            prior = geometry[bi, ai, k, j]
            assert ok == np.isfinite(prior).all()
            if ok:
                np.testing.assert_allclose(geom, prior, rtol=0, atol=1.e-9)
                data = tr.reduce(light, t, ims, blur, eps, window(geom, blur, norm), [])
                if data is not None:
                    assert np.isfinite(data).all()
                    out[k, j] = data[:, :2]
    print(beam, angle, np.isfinite(out[..., 0, 0]).sum(), flush=True)
    return out


def quantile(mu, p):
    return brentq(lambda x: ndtr(x-mu).mean()-p, mu.min()-10, mu.max()+10)


with ThreadPoolExecutor(max_workers=4) as pool:
    scores = np.array(list(pool.map(sample, np.ndindex(2, 8)))).reshape(2, 8, 2, 128, 6, 2)
np.savez_compressed("scores_pair.npz", scores=scores, centres=centres)
angles, rates = [], []
models = ("gas", "total", "Q", "null55", "null40", "null70")
for bi, k in np.ndindex(2, 2):
    beam, snr = bi+1, (30, 100)[k]
    group = scores[bi, :, k]
    for method in ("held_out", "old_pair"):
        for ai, test in enumerate(group):
            lo, hi = limits[beam, snr]
            if method == "held_out":
                train = group[np.arange(8)%4 != ai%4, :, 3, 1]
                mu = train[np.isfinite(train)]
                lo, hi = [quantile(mu, p) for p in (.025, .975)]
            kept = test[np.isfinite(test[:, 0, 0])]
            assert len(kept)
            for name, data in zip(models, kept.transpose(1, 0, 2)):
                z, mu = data.T
                angles.append(dict(beam=beam, snr=snr, calibration=method, angle=45*ai, model=name,
                                   n=len(z), lo=lo, hi=hi, rise=ndtr(mu-hi).mean(), fall=ndtr(lo-mu).mean(),
                                   rises=int((z>hi).sum()), falls=int((z<lo).sum())))
        block = angles[-8*len(models):]
        for name in models:
            rows = [t for t in block if t["model"] == name]
            n = sum(t["n"] for t in rows)
            rates.append(dict(beam=beam, snr=snr, calibration=method, model=name, n=n,
                              **{key:sum(t[key]*t["n"] for t in rows)/n for key in ("rise","fall")},
                              **{key:sum(t[key] for t in rows) for key in ("rises","falls")}))
write("angles", angles)
write("power", rates)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, (left, right) = plt.subplots(1, 2, figsize=(9.2, 3.9), layout="constrained")
hosts.sort(key=lambda t: float(t["closest"]))
x = [float(t["closest"]) for t in hosts]
left.barh(range(8), x, color=["#008372"]+["#8598aa"]*7)
left.set_yticks(range(8), [t["host"] for t in hosts])
left.set_ylim(7.8, -2.)
left.axvline(.03, ymax=.85, color="#973d18", ls="--")
left.text(.034, .2, "0.03 dex", color="#973d18")
left.text(.04, .91, "Closest match in baryonic acceleration", transform=left.transAxes)
left.set_xlabel(r"Minimum $|\Delta\log_{10}g_{\rm bar}|$ (dex)")
xx = np.arange(4)
for j, (model, tail, label, col) in enumerate([("total","fall","Total decline","#335689"),
                                              ("Q","rise","QUMOND rise","#008372")]):
    p = [100*t[tail] for t in rates if t["model"] == model and t["calibration"] == "held_out"]
    right.bar(xx+.36*(j-.5), p, .35, color=col, label=label)
right.set_xticks(xx, ["1 / 30", "1 / 100", "2 / 30", "2 / 100"])
right.set_ylim(0, 135)
right.set_yticks([0,25,50,75,100])
right.set_xlabel("Beam FWHM (kpc) / peak S/N")
right.set_ylabel("Sign detected (%)")
right.text(.04,.91,"m11b mock observations",transform=right.transAxes)
right.legend(loc="upper left", bbox_to_anchor=(0,.89), ncol=2, frameon=False, columnspacing=1)
fig.savefig("power.png", dpi=145)
fig.savefig("power.pdf")
print("PAIR_POWER_VERIFIED")
