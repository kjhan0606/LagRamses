"""NGC 2403 pilot. Signed excess pairs and simultaneous speed-error envelopes."""
import hashlib
import json
import math
from itertools import combinations
from pathlib import Path

import numpy as np

from rar_zoom_spherical import shape_interval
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
    return intersect(a, b, geometry)


def intersect(a, b, geometry):
    if np.any((a == 0) & (b > 0)):
        return None
    lower = max(geometry[0], np.max(b[a > 0]/a[a > 0], initial=-np.inf))
    upper = min(geometry[1], np.min(b[a < 0]/a[a < 0], initial=np.inf))
    return [lower, upper] if lower <= upper else None


def required(r, v, err, baryon, fixed=None):
    def allowed(k):
        return interval(*bounds(r, v, err, k), baryon, fixed)

    return threshold(allowed)


def threshold(allowed):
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


class SphericalEnvelope:
    """Minimum nondecreasing, concave mass as a function of enclosed volume."""

    def __init__(self, radii):
        r = np.r_[0., radii]
        if len(r) < 3 or not np.all(np.diff(r) > 0) or not np.isfinite(r).all():
            raise ValueError("Require increasing positive radii")
        volume = r**3
        # Constant continuations of earlier lower bounds, including zero.
        j, i = np.tril_indices(len(r))
        keep = j > 0
        i, j = i[keep], j[keep]
        # Chords connecting lower bounds on opposite sides of a ring.
        a, b, c = np.array(list(combinations(range(len(r)), 3))).T
        weight = (volume[b]-volume[a])/(volume[c]-volume[a])
        self.left = np.r_[i, a]
        self.right = np.r_[i, c]
        self.mid = np.r_[j, b]
        self.w = np.r_[np.zeros(len(i)), weight]
        self.r = r

    def lines(self, lower):
        return (1-self.w)*lower[self.left] + self.w*lower[self.right]

    def mass(self, g):
        return np.r_[0., g]*self.r**2

    def minimum(self, g):
        mass = np.zeros_like(self.r)
        np.maximum.at(mass, self.mid, self.lines(self.mass(g)))
        return mass[1:]/self.r[1:]**2

    def fit(self, v, err, baryon, geometry=GEOMETRY):
        r = self.r[1:]
        base = self.mass(baryon)
        rhs = base[self.mid]-self.lines(base)

        def allowed(k):
            lo, hi = bounds(r, v, err, k)
            lhs = self.mass(hi)[self.mid]-self.lines(self.mass(lo))
            return intersect(lhs, rhs, geometry)

        result = threshold(allowed)
        scale_value = float(np.mean(result["feasible_scale"]))
        lo, hi = bounds(r, v, err, result["min_error_multiplier"])
        halo = self.minimum(scale_value*lo-baryon)
        total = baryon+halo
        slack = 1.e-10*np.max(total)
        if np.any(total > scale_value*hi+slack) or np.any(total < scale_value*lo-slack):
            raise ValueError("Infeasible reconstructed halo")
        slopes = np.diff(self.mass(halo))/np.diff(self.r**3)
        tol = 1.e-10*np.max(total/r)
        if np.min(slopes) < -tol or np.max(np.diff(slopes)) > tol:
            raise ValueError("Invalid shell densities")
        return dict(**result, scale=scale_value, halo_m_s2=halo.tolist())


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


def pair_accuracy(target, witness, sigma, *, independent_floor=1.):
    """Equal prior Gaussian accuracy for one fixed pair, never a population average.

    Covariance must dominate independent_floor squared times diag(sigma squared).
    Equality gives the exact accuracy for the supplied pair. The bound using k
    alone also works when only the simultaneous residual tolerance is available.
    """
    q,h,e = (np.asarray(x,float) for x in (target,witness,sigma))
    if (q.ndim!=1 or not len(q) or q.shape!=h.shape or q.shape!=e.shape
            or not np.isfinite([q,h,e]).all() or np.any(e<=0)
            or not 0<independent_floor<=1):
        raise ValueError("Expected matching speeds and positive Gaussian error scales")
    residual = (h-q)/e
    norm = float(np.linalg.norm(residual))
    envelope = float(np.sqrt(len(q))*np.max(abs(residual)))
    def accuracy(d):
        return .5*(1+math.erf(d/(2*math.sqrt(2)*independent_floor)))
    return dict(independent_floor=independent_floor,standardized_residual_norm=norm,
                accuracy_upper=accuracy(norm),envelope_accuracy_upper=accuracy(envelope))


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
    envelope = SphericalEnvelope(r)
    joint = [dict(ml=m,
                  density_vs_observed=envelope.fit(v, err, b[k]),
                  density_vs_qumond=envelope.fit(data["vqumond"][k], err, b[k], (1., 1.)),
                  qumond=required(r,v,err,b[k],q[k]),
                  decreasing_excess=required(r,v,err,b[k])) for k,m in enumerate(ml)]
    for k,row in enumerate(joint):
        fit = row["density_vs_qumond"]
        witness = np.sqrt((b[k]+fit["halo_m_s2"])*r*KPC_M/1.e6)
        row["potential_shape"] = {}
        for label,tolerance in (("spherical_tolerance",fit["min_error_multiplier"]),("one_error",1.)):
            low,high = bounds(r,data["vqumond"][k],err,tolerance)
            row["potential_shape"][label] = shape_interval(r,low-b[k],high-b[k])
        row["fixed_pair_gaussian"] = pair_accuracy(data["vqumond"][k],witness,err)
    return dict(ml=ml, radii_kpc=r.tolist(), units="outer minus inner excess in m/s^2", geometry=GEOMETRY,
                counts={str(t):sum(p["worst_offset_dex"] <= t+1.e-14 for p in pairs) for t in GRID},
                pairs=pairs, all_rings=joint)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"results/ngc2403_external_halo_1324385/rings.csv"
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Unexpected NGC 2403 table")
    result = analyze(np.genfromtxt(path, delimiter=",", names=True))
    with open("excess.json", "x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
