"""Can projected gas moments diagnose failure of the circular orbit approximation?"""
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
keep = (radii >= 1.5) & (radii < 9.5)
dx = .05
n = round(44/dx)
coords = (np.arange(n)-(n-1)/2)*dx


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
    assert col("stable")[keep].min() == 1
    total, q = col("v_total"), col("v_Q")

    def circular(curve):
        return np.interp(R, np.r_[0., radii], np.r_[0., curve])*s*u/np.maximum(R, 1.e-12)

    def map2d(a):
        return np.bincount(ix*n+iy, weights=w*a, minlength=n*n).reshape(n, n)

    lcdm, qumond = circular(total), circular(q)
    # All three use identical positions, emissivity and beam.
    maps = np.stack([map2d(a) for a in (1., native, native**2, lcdm, lcdm**2, qumond, qumond**2,
                                         ((R < radii[0]) | (R > radii[-1])).astype(float))])
    np.testing.assert_allclose(maps[0].sum(), w.sum(), rtol=1.e-11)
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
        mass, *moments, outside = fields[:, sel]
        den = add(mass*f*f)
        assert den[keep].min() > 0
        aperture = keep[bins]
        support = outside[aperture].sum()/mass[aperture].sum()
        samples = {}
        for j, mode in enumerate(("native", "LCDM", "QUMOND")):
            first, second = moments[2*j:2*j+2]
            fit = np.divide(add(first*f), den, out=np.zeros_like(den), where=den > 0)
            if mode == "native" and inclination == 60:
                old = [float(t["vlos_fit"]) for t in previous if t["halo"] == label and
                       (float(t["angle"]), float(t["beam"]), float(t["pixel"])) == (deg, beam, dx)]
                np.testing.assert_allclose(fit, old, atol=1.e-8, rtol=0.)
            # At each radius a single nonnegative velocity fits both halves.
            pred = np.maximum(fit[bins], 0.)*f
            mu = np.divide(first, mass, out=np.zeros_like(mass), where=mass > 0.)
            line = add(second-first*mu)
            residual = add(mass*(mu-pred)**2)
            signal = add(mass*pred**2)
            energy = add(second)
            np.testing.assert_allclose(line+residual+signal, energy, rtol=1.e-10)
            assert line.min() >= -1.e-11*energy.max()

            def ratio(x):
                return signal[keep].sum()/x[keep].sum()

            score, resolved = ratio(energy), ratio(energy-line)
            assert 0 <= score <= resolved+1.e-10 <= 1.000000001
            tags = dict(halo=label, az=deg, inc=inclination, beam=beam, source=mode)
            for k in np.where(keep)[0]:
                details.append(dict(**tags, R=radii[k], v=fit[k], signal=signal[k], residual=residual[k],
                                    width=line[k], energy=energy[k]))
            samples[mode] = (fit, dict(**tags, score=score, resolved=resolved,
                                       extrapolated=support, rms_total=rms(fit-total), rms_Q=rms(fit-q)))
        for mode, (fit, row) in samples.items():
            a = rms(fit-samples["LCDM"][0])
            b = rms(fit-samples["QUMOND"][0])
            summary.append(dict(**row, forward_total=a, forward_Q=b, nearer_Q=int(b < a)))
            if mode != "native":
                assert (b < a) == (mode == "QUMOND")
    return details, summary


detail, kin, counts = [], [], []
for halo in ("m11i", "m11e"):
    z = np.load(halo+"_native.npz", allow_pickle=False)["gas"]
    args = [(halo, z, deg, inc) for inc in (40, 60, 75) for deg in range(0, 360, 45)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        for rows, results in pool.map(project, args):
            detail.extend(rows)
            kin.extend(results)
    for beam in (0., 1., 2.):
        for source in ("native", "LCDM", "QUMOND"):
            sel = [t for t in kin if (t["halo"], t["beam"], t["source"]) == (halo, beam, source)]
            assert len(sel) == 24
            for key in ("resolved", "score"):
                for cut in (.7, .8, .9):
                    ok = [t for t in sel if t[key] >= cut]
                    values = [t[key] for t in sel]
                    counts.append(dict(halo=halo, beam=beam, source=source, metric=key, cut=cut,
                                       lo=min(values), median=np.median(values), hi=max(values),
                                       passed=len(ok), nearer_Q=sum(t["nearer_Q"] for t in sel),
                                       passed_Q=sum(t["nearer_Q"] for t in ok),
                                       extrapolated_max=max(t["extrapolated"] for t in sel)))
    print(halo, flush=True)
write("kin", kin)
write("detail", detail)
write("counts", counts)
print("MOMENT_SELECTION_VERIFIED")
