"""Explore two interior radii after the outer IC 1954 coverage test failed."""
import csv
import json
import sys
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import norm

from ddo52_fixed_field import M_PER_KPC, dc14_dm_v2, dm_v2, halo_parameters


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def key(row):
    return row["origin"], row["geometry"], int(row["mesh"]), float(row["co_factor"])


root = Path(sys.argv[1])
meta = json.loads((root / "report.json").read_text())
stellar = meta["stellar_msun"]
angles = np.arange(40, 137, 16)
rad = angles[:5] * (meta["radii_kpc"][0]/40)
np.testing.assert_allclose(rad[::2], meta["radii_kpc"], rtol=1e-12)
samples = {}
support = np.full((7, 11), -1)
for row in read(root / "radial_samples.csv"):
    k = key(row), row["model"]
    i, = np.flatnonzero(angles == int(row["radius_arcsec"]))
    j = int(row["pair"])
    flag = int(row["covered"])
    assert 0 <= j < 11 and flag in (0, 1) and support[i,j] in (-1, flag)
    support[i,j] = flag
    a = samples.setdefault(k, np.full((7, 11), np.nan))
    assert np.isnan(a[i,j])
    a[i,j] = (float(row["plus_ms2"]) + float(row["minus_ms2"]))/2
    if i < 5:
        np.testing.assert_allclose(float(row["radius_kpc"]), rad[i], rtol=1e-12)
assert len(samples) == 40 and all(np.isfinite(a).all() for a in samples.values())
assert (support >= 0).all()
np.testing.assert_array_equal(support, support[:, ::-1])
coverage = {}
for label, select in (("original", [0,2,4]), ("outer", [0,2,4,6]), ("seven", range(7)),
                      ("interior", range(5))):
    use = support[list(select)].all(axis=0)
    coverage[label] = dict(pair_indices=np.flatnonzero(use).tolist(), passes=bool(use.sum() >= 7 and use[5]))
assert not coverage["outer"]["passes"] and not coverage["seven"]["passes"]
assert coverage["interior"] == coverage["original"] and coverage["interior"]["passes"]
np.testing.assert_array_equal(np.flatnonzero(use), np.arange(1,10))
speeds = {}
for k, a in samples.items():
    mean = a[:5, use].mean(axis=1)
    assert (mean > 0).all()
    speeds[k] = np.sqrt(mean * rad * M_PER_KPC) / 1000


@lru_cache(maxsize=8192)
def dark(model, ds, dc):
    halo = halo_parameters(stellar, float(ds), float(dc))
    if model == "nfw":
        return dm_v2(rad, *halo)
    assert model == "dc14"
    v2, info = dc14_dm_v2(rad, stellar, *halo)
    assert .01 * info["dc14_r92p8c_kpc"] < rad[0] < rad[-1] < info["dc14_r92p8c_kpc"]
    return v2


original = read(root / "predictions.csv")
assert len(original) == 400
for row in original:
    k, name = key(row), row["model"]
    if (k, name) in speeds:
        value = speeds[k, name]
    else:
        value = np.sqrt(speeds[k, "newton"]**2 + dark(name, float(row["stellar_relation_offset_dex"]),
                                                       float(row["concentration_offset_dex"])))
    np.testing.assert_allclose(value[::2], [float(row[f"speed_{r}_kms"]) for r in angles[:5:2]], rtol=1e-11)

bounds = np.array([.15, .11])
grid = np.array(list(product(*[np.linspace(-b, b, 21) for b in bounds])))
sources = sorted(k for k, name in samples if name == "newton" and k[2] == 512)
assert len(sources) == 16
rows = []
for family in ("nfw", "dc14"):
    bank = np.stack([dark(family, *p) for p in grid])
    # Same covariance submatrix for the original radii and the denser sampling.
    for rho in (0., .5):
        covariance = rho**np.abs(np.subtract.outer(np.arange(5), np.arange(5)))
        for count, ix in ((3, [0,2,4]), (5, list(range(5)))):
            cov = covariance[np.ix_(ix, ix)]
            white = np.linalg.inv(np.linalg.cholesky(cov))
            design = np.column_stack([np.ones(count), rad[ix]])
            basis = np.linalg.qr(white @ design, mode="complete")[0][:, 2:].T @ white
            np.testing.assert_allclose(basis @ design, 0, atol=1e-13)
            np.testing.assert_allclose(basis @ cov @ basis.T, np.eye(count-2), atol=1e-13)
            candidates = []
            for a, b in product(sources, repeat=2):
                delta = speeds[a,"qumond"] - np.sqrt(speeds[b,"newton"]**2 + bank)
                dist = np.linalg.norm(delta[:,ix] @ basis.T, axis=1)
                candidates.append((float(dist.min()), a, b, int(dist.argmin())))
            for scope in ("pooled", "geometry", "identical", "nominal_identical"):
                def allowed(a,b):
                    return (scope == "pooled" or (scope == "geometry" and a[:2] == b[:2]) or
                            (scope == "identical" and a == b) or (a == b and a[3] == 1.))
                choices = sorted(c for c in candidates if allowed(c[1], c[2]))
                best = None
                for _, a, b, j in choices[:8]:
                    def residual(p):
                        diff = speeds[a,"qumond"] - np.sqrt(speeds[b,"newton"]**2 + dark(family,*p))
                        return basis @ diff[ix]
                    fit = least_squares(residual, grid[j], bounds=(-bounds,bounds), max_nfev=120)
                    for p in (grid[j], fit.x):
                        distance = float(np.linalg.norm(residual(p)))
                        if best is None or distance < best[0]:
                            best = distance, a, b, p
                d, a, b, p = best
                halo = np.sqrt(speeds[b,"newton"]**2 + dark(family,*p))
                delta = (speeds[a,"qumond"] - halo)[ix]
                affine = np.linalg.lstsq(white @ design, white @ delta, rcond=None)[0]
                remaining = delta - design @ affine
                np.testing.assert_allclose(np.linalg.norm(white @ remaining), d, atol=1e-11)
                if count == 3:
                    contrast = np.array([-.5, 1., -.5])
                    np.testing.assert_allclose(abs(contrast @ delta)/np.sqrt(contrast @ cov @ contrast), d, atol=1e-11)
                rows.append(dict(halo=family, scope=scope, adjacent_correlation=rho, rings=count,
                                 grid_distance_kms=choices[0][0], feasible_distance_kms=d,
                                 oracle_power_sigma1=float(norm.cdf(d - norm.ppf(.95))),
                                 sigma_for_power90_kms=float(d/(norm.ppf(.95)+norm.ppf(.90))),
                                 q_source=a, halo_source=b, halo_offsets_dex=p.tolist(),
                                 added_offset_slope=affine.tolist(), residual_kms=remaining.tolist()))
print(json.dumps(dict(support=support.sum(axis=1).tolist(), coverage=coverage,
                      verified_original_rows=len(original), rows=rows), indent=2, allow_nan=False))
