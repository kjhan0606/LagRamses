"""Conditional maximum residual test for the archived local NGC 2403 designs."""
from math import erfc, sqrt

import numpy as np

from ngc2403_joint_shape import contrasts, model_profiles, radial_tests, ring_covariances, shape_coordinates


def directions(radius, profiles, covariance):
    """One unit-noise matched filter per local row of the published design."""
    filters, metadata = [], []
    for kind, width, origin, label in radial_tests(radius):
        if width is None:
            continue
        take = np.ones(len(radius), bool) if label is None else np.floor(radius/width) == label
        r = radius[take]
        w, _ = contrasts(r, width, origin)
        t = shape_coordinates(w, np.linalg.cholesky(covariance[np.ix_(take, take)]))
        for ml, ds, dc, q, n in profiles:
            if label is not None and (ds or dc):
                continue
            d = t @ (q-n)[take]
            norm = np.linalg.norm(d)
            if norm <= 1.e-11:
                continue
            row = np.zeros(len(radius))
            row[take] = (d/norm) @ t
            filters.append(row)
            metadata.append(dict(scope=kind, width_kpc=width, origin_kpc=origin,
                                 first_kpc=r[0], last_kpc=r[-1], template_ml=ml,
                                 template_ds=ds, template_dc=dc, template_distance=norm))
    if not filters:
        raise ValueError("No identifiable local model difference")
    return np.stack(filters), metadata


def maxima(filters, covariance, draws, seed):
    """A single mock ring vector drives every template and overlapping bin."""
    factor = filters @ np.linalg.cholesky(covariance)
    np.testing.assert_allclose(np.linalg.norm(factor, axis=1), 1., rtol=1.e-10, atol=0)
    rng = np.random.default_rng(seed)
    out = np.empty(draws)
    for start in range(0, draws, 1024):
        part = out[start:start+1024]
        noise = rng.standard_normal((len(part), len(covariance)))
        part[:] = np.max(abs(noise @ factor.T), axis=1)
    return out


def assess(filters, metadata, simulated, observed, nulls):
    rows = []
    for (family, ml, ds, dc), profile in nulls.items():
        z = filters @ (observed-profile)
        if not np.isfinite(z).all():
            raise ValueError("Nonfinite residual")
        index = int(np.argmax(abs(z)))
        peak = abs(z[index])
        count = int(np.count_nonzero(simulated >= peak))
        rows.append(dict(null_family=family, null_ml=ml, null_ds=ds, null_dc=dc,
                         **metadata[index], signed_z=z[index], single_tail=erfc(peak/sqrt(2)),
                         exceedances=count, draws=len(simulated),
                         scan_tail=(count+1)/(len(simulated)+1)))
    for row in rows:
        row["family_tail"] = max(r["scan_tail"] for r in rows if r["null_family"] == row["null_family"])
    return rows


def local_scan(rings, haloes, draws=100000, seed=240301):
    radius, speed, error, profiles = model_profiles(rings, haloes)
    nulls = {}
    for ml, ds, dc, q, n in profiles:
        nulls["QUMOND", ml, None, None] = q
        nulls["NFW", ml, ds, dc] = n
    observed = 2*np.log10(speed)-np.log10(radius)
    for length, cov in ring_covariances(radius, 2*error/(speed*np.log(10))).items():
        filters, metadata = directions(radius, profiles, cov)
        simulated = maxima(filters, cov, draws, seed)
        for row in assess(filters, metadata, simulated, observed, nulls):
            yield dict(correlation_length_kpc=length, templates=len(filters), seed=seed,
                       null_max_q95=np.quantile(simulated, .95), **row)
