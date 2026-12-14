"""NGC 2403 pilot. Signed excess pairs and simultaneous speed-error envelopes."""
import hashlib
import json
from pathlib import Path

import numpy as np

from rar_pilot_equal_gbar import GRID, KPC_M, STRIDES, contrast_weights

DIGEST = "5aa666ca0adbbf86e5555e28ca71de2e3830fa1421f56d7d87eddbfbb55e56ec"


def scale(distance, inclination):
    return 3.16 / distance * (np.sin(np.deg2rad(63)) / np.sin(np.deg2rad(inclination)))**2


GEOMETRY = (scale(3.32, 66), scale(3., 60))


def bounds(r, v, err, k):
    factor = 1.e6 / (KPC_M * r)
    return factor * np.maximum(v-k*err, 0)**2, factor * (v+k*err)**2


def interval(lo, hi, baryon, fixed=None, geometry=GEOMETRY):
    """Intersect scalar inequalities a*s >= b at a common observed acceleration scale s."""
    if fixed is None:
        i, j = np.triu_indices(len(lo), 1)
        a = np.r_[hi, hi[i]-lo[j]]
        b = np.r_[baryon, baryon[i]-baryon[j]]
    else:
        a = np.r_[hi, -lo]
        b = np.r_[fixed, -fixed]
    if np.any((a == 0) & (b > 0)):
        return None
    lower = max(geometry[0], np.max(b[a > 0]/a[a > 0], initial=-np.inf))
    upper = min(geometry[1], np.min(b[a < 0]/a[a < 0], initial=np.inf))
    return [lower, upper] if lower <= upper else None


def required(r, v, err, baryon, fixed=None):
    def allowed(k):
        return interval(*bounds(r, v, err, k), baryon, fixed)

    left, right = 0., 1.
    if allowed(0.) is not None:
        right = 0.
    while allowed(right) is None:
        right *= 2
        if right > 1.e8:
            raise ValueError("No finite error envelope found")
    for _ in range(48):
        mid = (left+right)/2
        if allowed(mid) is None:
            left = mid
        else:
            right = mid
    return dict(min_error_multiplier=right, feasible_scale=allowed(right),
                scale_at_one_error=allowed(1.))


def matches(r, vbar, g):
    # Deduplicate centres when several disjoint triplet choices use the same pair.
    pairs = {}
    for stride in STRIDES:
        idx, _ = contrast_weights(np.log10(r), stride)
        span = r[idx[:, 2]]-r[idx[:, 0]]
        idx = idx[(r[idx[:, 0]] >= 1) & (span >= .5) & (span <= 4)
                  & (vbar[:, idx] >= 10).all(axis=(0, 2))]
        for left, i, right in idx:
            for j in idx[idx[:, 0] > right, 1]:
                pairs.setdefault((int(i), int(j)), []).append(int(stride))
    offsets = {key: np.log10(g[:, key[1]]/g[:, key[0]]) for key in pairs}
    return sorted([(float(max(abs(offsets[key]))), key, pairs[key]) for key in pairs])


def analyze(table):
    ml = [.29, .41, .5, .7]
    data = np.stack([table[table["stellar_ml"] == m] for m in ml])
    if data.shape != (4, 64) or table.size != data.size:
        raise ValueError("Unexpected ring grid")
    for name in ("radius_kpc", "vobs", "sigma_vobs"):
        if not (data[name] == data[name][0]).all():
            raise ValueError("Inconsistent ring data")
    r, v, err = (data[name][0] for name in ("radius_kpc", "vobs", "sigma_vobs"))
    if np.any(np.diff(r) <= 0):
        raise ValueError("Unordered rings")
    for name in ("radius_kpc", "vobs", "sigma_vobs", "vbar", "vqumond", "vnfw"):
        if not np.all(np.isfinite(data[name]) & (data[name] > 0)):
            raise ValueError(name)
    b, q, n = (data[name]**2 * 1.e6 / (r*KPC_M) for name in ("vbar", "vqumond", "vnfw"))
    np.testing.assert_allclose(b, data["gbar_m_s2"], rtol=1.e-12)
    if np.any(np.diff(n-b, axis=1) >= 0):
        raise ValueError("NFW acceleration must decrease")
    candidates = matches(r, data["vbar"], b)
    lo, hi = bounds(r, v, err, 1.)
    obs = bounds(r, v, err, 0.)[0]
    pairs = []
    for gap, (i, j), strides in candidates:
        db = b[:, j]-b[:, i]
        low = min(s*(lo[j]-hi[i]) for s in GEOMETRY)-db
        high = max(s*(hi[j]-lo[i]) for s in GEOMETRY)-db
        pairs.append(dict(radii_kpc=[r[i],r[j]], strides=strides, worst_offset_dex=gap,
                          gbar_offset_dex=np.log10(b[:, j]/b[:, i]).tolist(),
                          observed=(obs[j]-obs[i]-db).tolist(),
                          observed_low=low.tolist(), observed_high=high.tolist(),
                          qumond=(q[:, j]-q[:, i]-db).tolist(), nfw=(n[:, j]-n[:, i]-db).tolist()))
    joint = [dict(ml=m, qumond=required(r,v,err,b[k],q[k]),
                  decreasing_excess=required(r,v,err,b[k])) for k,m in enumerate(ml)]
    return dict(ml=ml, units="outer minus inner excess in m/s^2", geometry=GEOMETRY,
                counts={str(t):sum(p["worst_offset_dex"] <= t+1.e-14 for p in pairs) for t in GRID},
                pairs=pairs, all_rings=joint)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"results/ngc2403_external_halo_1324385/rings.csv"
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Unexpected NGC 2403 table")
    result = analyze(np.genfromtxt(path, delimiter=",", names=True))
    with open("excess.json", "x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
