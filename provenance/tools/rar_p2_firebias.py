"""Measure the contribution of each component of the simulated gas velocity to the preference for QUMOND."""
import csv
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, ".")
from native import frame, unit, write


def read(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


rings = read("selection")
previous = read("views")
radii = np.arange(.75, 10.5, .5)
dx = .05
n = round(44/dx)
coords = (np.arange(n)-(n-1)/2)*dx

prior = {(t["halo"], int(t["az"]), int(t["inc"]), float(t["beam"])): t
         for t in read("kin") if t["source"] == "native"}


def project(case):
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

    def col(k):
        return np.array([float(t[k]) for t in rings if t["halo"] == label])

    np.testing.assert_allclose(col("R"), radii)
    keep = (radii >= 1.5) & (radii < 9.5)
    assert col("stable")[keep].min() == 1
    total, q = col("v_total"), col("v_Q")

    def circular(curve):
        return np.interp(R, np.r_[0., radii], np.r_[0., curve])*s*u/np.maximum(R, 1.e-12)

    def map2d(a):
        return np.bincount(ix*n+iy, weights=w*a, minlength=n*n).reshape(n, n)

    lcdm, qumond = circular(total), circular(q)

    cos, sin = u/np.maximum(R, 1.e-12), v/np.maximum(R, 1.e-12)
    vx, vy = gas[:, 4:7]@X, gas[:, 4:7]@Y
    phi = s*cos*(cos*vy-sin*vx)
    radial = s*sin*(cos*vx+sin*vy)
    vertical = c*(gas[:, 4:7]@normal)
    np.testing.assert_allclose(phi+radial+vertical, native, atol=1.e-9, rtol=0.)
    true_band = (R >= radii[0]) & (R <= radii[-1])
    # Repeat after removing all emitting cells that need radial extrapolation.
    maps = np.stack([map2d(mask*a) for mask in (1., true_band)
                     for a in (1., native, lcdm, qumond, phi, radial, vertical, native**2)])
    sky = np.hypot(coords[:, None], coords[None, :]/c)
    sel = (sky >= .5) & (sky < 10.5)
    bins = np.floor(2*sky[sel]).astype(int)-1
    f = s*(coords[:, None]/sky)[sel]

    def add(a):
        return np.bincount(bins, weights=a, minlength=len(radii))

    def rms(a):
        return np.sqrt(np.mean(a[keep]**2))


    details, summary = [], []
    for beam in (0., 1., 2.):
        sig = beam/(2.354820045*dx)
        fields = gaussian_filter(maps, (0., sig, sig), mode="constant", truncate=4.) if beam else maps
        for mask, sub in zip(("full", "in_range"), np.split(fields, 2)):
            mass, raw, ell, qq, pp, rr, zz, second = sub[:, sel]
            den = add(mass*f*f)
            assert den[keep].min() > 0

            def fit(moment):
                return np.divide(add(moment*f), den, out=np.zeros_like(den), where=den > 0.)

            data, l, qfit, p, r, z = map(fit, [raw, ell, qq, pp, rr, zz])
            np.testing.assert_allclose(data, p+r+z, rtol=0, atol=2.e-8)
            if inclination == 60 and mask == "full":
                old = [float(t["vphi_only"]) for t in previous if t["halo"] == label and
                       (float(t["angle"]), float(t["beam"]), float(t["pixel"])) == (deg, beam, dx)]
                np.testing.assert_allclose(p, old, atol=1.e-8, rtol=0.)
            if mask == "full":
                ref = prior[label, deg, inclination, beam]
                np.testing.assert_allclose([rms(data-l), rms(data-qfit)],
                                           [float(ref[k]) for k in ("forward_total", "forward_Q")], atol=1.e-8)
            # Positive difference of squared errors favours QUMOND.
            # Do not flip individual rings. Compare known spin with a global sign from projected data.
            orientation = 1 if add(raw*f)[keep].sum() >= 0 else -1
            for sense, sign in (("input", 1), ("projected", orientation)):
                d = qfit-l
                gap = (sign*data-l)**2-(sign*data-qfit)**2
                baseline = -d*d
                lag = 2*d*(sign*p-l)
                rad = 2*d*sign*r
                vert = 2*d*sign*z
                np.testing.assert_allclose(baseline+lag+rad+vert, gap, rtol=0, atol=2.e-6)
                signal = den*np.maximum(sign*data, 0.)**2
                energy = add(second)
                image = add(np.divide(raw**2, mass, out=np.zeros_like(raw), where=mass > 0))
                tags = dict(halo=label, az=deg, inc=inclination, beam=beam, mask=mask, sense=sense, sign=sign)
                args = dict(baseline=baseline, lag=lag, radial=rad, vertical=vert, gap=gap)
                summary.append(dict(**tags, **{k: a[keep].mean() for k, a in args.items()},
                                    circular_sep=rms(d), total=rms(sign*data-l), Q=rms(sign*data-qfit),
                                    phi_total=rms(sign*p-l), phi_Q=rms(sign*p-qfit),
                                    score=signal[keep].sum()/energy[keep].sum(),
                                    resolved=signal[keep].sum()/image[keep].sum()))
                if beam == 1 and sense == "input":
                    for k in np.where(keep)[0]:
                        details.append(dict(**tags, R=radii[k], **{name: a[k] for name, a in args.items()},
                                            L=l[k], Q=qfit[k], phi=p[k], vr=r[k], vz=z[k], gas=data[k]))
    return details, summary


detail, bias, stats = [], [], []
for halo in ("m11i", "m11e"):
    z = np.load(halo+"_native.npz", allow_pickle=False)["gas"]
    args = [(halo, z, deg, inc) for inc in (40, 60, 75) for deg in range(0, 360, 45)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        for rows, results in pool.map(project, args):
            detail.extend(rows)
            bias.extend(results)

    for beam in (0., 1., 2.):
        for mask in ("full", "in_range"):
            for sense in ("input", "projected"):
                rows = [t for t in bias if (t["halo"], t["beam"], t["mask"], t["sense"]) == (halo, beam, mask, sense)]
                assert len(rows) == 24
                stats.append(dict(halo=halo, beam=beam, mask=mask, sense=sense,
                                  flips=sum(t["sign"] < 0 for t in rows),
                                  Q=sum(t["gap"] > 0 for t in rows),
                                  phi_Q=sum(t["phi_Q"] < t["phi_total"] for t in rows),
                                  pass80=sum(t["resolved"] >= .8 for t in rows),
                                  pass80_Q=sum(t["resolved"] >= .8 and t["gap"] > 0 for t in rows),
                                  **{k+"_mean": np.mean([t[k] for t in rows])
                                     for k in ("baseline", "lag", "radial", "vertical", "gap")},
                                  **{k+"_median": np.median([t[k] for t in rows])
                                     for k in ("total", "Q", "circular_sep", "resolved", "score")}))
    print(halo, flush=True)
write("components", detail)
write("bias", bias)
write("summary", stats)
print("VELOCITY_COMPONENTS_VERIFIED")
