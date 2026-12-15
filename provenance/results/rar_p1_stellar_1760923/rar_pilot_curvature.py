"""Partition the same-halo QUMOND minus NFW log acceleration gap."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from rar_continuous_halo import halo_mesh, sensitivity, transforms


def components(r, w, cov):
    r = np.asarray(r, float)
    if r.ndim != 1 or len(r) < 4 or not np.isfinite(r).all() or min(r) <= 0 or min(np.diff(r)) <= 0:
        raise ValueError("Invalid radius grid")
    maps = transforms(w, cov)
    full, bends = maps["full"], maps["bends"]
    x = np.log10(r)
    columns = full @ np.vander((x-x.mean())/np.ptp(x), 3, increasing=True)
    trend = np.linalg.qr(columns)[0].T
    basis = np.vstack((trend, np.linalg.solve(full.T, bends.T).T))
    if not len(bends) or not np.allclose(basis@basis.T, np.eye(len(basis)), atol=1e-10, rtol=0):
        raise ValueError("Require balanced bends orthogonal to the quadratic trend")
    rest = np.linalg.qr(basis.T, mode="complete")[0][:, len(basis):].T
    return maps["free_scale"], (trend[1:]@full, bends, rest@full)


def shares(gap, envelope, shape, parts):
    # Ordered GLS components. Curvature is orthogonal to slope and offset.
    trend, bends, residual = parts
    parts = (trend[:1], trend[1:], bends, residual)
    values = [abs(gap@t.T) for t in parts]
    errors = [envelope(t) for t in parts]
    power = np.stack([np.sum(v*v, axis=-1) for v in values])
    total = power.sum(axis=0)
    np.testing.assert_allclose(total, np.sum((gap@shape.T)**2, axis=-1), atol=1e-16, rtol=1e-9)
    i = np.unravel_index(total.argmin(), total.shape)
    out = dict(remainder_rank=len(residual), min_shape_node=list(map(int, i)),
               min_shape_node_squared=dict(slope=float(values[0][i][0]**2),
                                           curvature=float(power[1][i]),
                                           bends=float(power[2][i]), remainder=float(power[3][i])))
    # Bound each fraction at a common halo in each nearest-corner quadrant.
    groups = {
        "slope_in_shape": ([0], [1,2,3]),
        "curvature_in_shape": ([1], [0,2,3]),
        "bend_in_shape": ([2], [0,1,3]),
        "nonquadratic_in_shape": ([2,3], [0,1]),
        "bend_in_nonquadratic": ([2], [3]),
        "bend_after_slope": ([2], [1,3]),
    }
    bounds = {name: [np.inf, 1., 0.] for name in groups}
    for a in (0,1):
        for b in (0,1):
            ix = np.s_[a:a+total.shape[0]-1, b:b+total.shape[1]-1]
            def squared(sign):
                return np.stack([np.sum(np.maximum(0., v[ix]+sign*e)**2, axis=-1)
                                 for v,e in zip(values,errors)])
            low, high = squared(-1), squared(1)
            for name, (num, other) in groups.items():
                nl, nh = low[num].sum(axis=0), high[num].sum(axis=0)
                dl, dh = low[other].sum(axis=0), high[other].sum(axis=0)
                # Optimize numerator and complementary power in opposite directions
                # within one quadrant, never across different halo cells.
                lower = np.divide(nl, nl+dh, out=np.zeros_like(nl), where=nl+dh>0)
                upper = np.divide(nh, nh+dl, out=np.ones_like(nh), where=nh+dl>0)
                floor, left, right = bounds[name]
                bounds[name] = [min(floor, (nl+dl).min()), min(left, lower.min()),
                                max(right, upper.max())]
    for name, (num, other) in groups.items():
        n = power[num].sum(axis=0)
        den = n+power[other].sum(axis=0)
        floor, left, right = bounds[name]
        result = dict(lower=None, sample_min=None, sample_max=None, upper=None,
                      denominator_distance_min_bounds=[float(np.sqrt(floor)), float(np.sqrt(den.min()))])
        if floor > 1e-20:
            fraction = n/den
            if not (0 <= left <= fraction.min()+1e-10 and fraction.max() <= right+1e-10 and right <= 1):
                raise ValueError("Invalid fraction bound")
            result.update(lower=float(left), sample_min=float(fraction.min()),
                          sample_max=float(fraction.max()), upper=float(right))
        out[name] = result
    return out


def analyze(r, b, q, w, anchors, covs, cells=128, *, observed=None):
    for name, cases in anchors.items():
        masses = [c["dmo_m200c_msun"] for c in cases]
        m, dc, gap, envelope = halo_mesh(r, b, q, w, (min(masses), max(masses)), cells)
        extra = {}
        if observed is not None:
            from rar_bend_location import locate
            extra["location"] = locate(r, w, q, *observed, gap, envelope)
        for label, cov in covs.items():
            result = shares(gap, envelope, *components(r, w, np.asarray(cov)))
            i, j = result["min_shape_node"]
            yield dict(anchor=name, covariance=label, mass_msun=float(m[i,0,0]),
                       offset_dex=float(dc[j]), **extra, **result)


def main(locations=False):
    from ngc7793_bend_data import main as replay
    root = Path(__file__).resolve().parents[1]/"results"
    def read(name, digest=None):
        raw = (root/name).read_bytes()
        if digest and hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(name)
        return json.loads(raw)

    replay(True)  # Includes the archived NGC 7793 bend digest check.
    rows = []
    anchors = read("ngc7793_photometric_halo_20261203/summary.json")["nfw_plus_baryons"]
    for scan in json.loads(Path("profile.json").read_text())["scan"]:
        r = np.array(scan["radii_kpc"])
        observed = (scan["observations"]["sparc_speed_km_s"]["speed_kms"], scan["errors_kms"])
        covs = sensitivity(r, *observed)
        for item in analyze(r, scan["baryon_v2"], scan["qumond_kms"], np.array(scan["weights"]), anchors, covs,
                            observed=observed if locations else None):
            rows.append(dict(galaxy="NGC7793", tolerance_dex=scan["tolerance_dex"], **item))

    data = read("ddo154_force_grid_1749741/profile.json",
                "827c7c8264243893dd3c53dff34f2de9acf4291d8bd1e80cf2bb1aab13608885")
    anchors = read("ddo154_photometric_halo_20261203/summary.json",
                   "14fa53cb68a88edce0178e42f95b286caa01f67b67131ed71f7f8d7fc26cae98")["observations"]["SPARC"]["anchors"]
    idx = data["scored_indices"]
    r = np.array(data["field_radii_kpc"])[idx]
    for field in data["settings"]:
        b = np.array(field["baryon_kms"])[idx]**2
        q = np.array(field["qumond_kms"])[idx]
        for tracer in ("cb1989", "circular"):
            covs = data["observations"][tracer]["cov_dex2"]
            v = np.array(data["observations"][tracer]["speed_kms"])
            # Invert sensitivity() on the archived diagonal before using the exact speed box.
            err = v*np.log(10)*np.sqrt(np.diag(covs["diagonal"]))/2
            observed = (v, err)
            for item in analyze(r, b, q, np.array(data["weights"]), anchors, covs,
                            observed=observed if locations else None):
                rows.append(dict(galaxy="DDO154", tolerance_dex=.05, tracer=tracer, **item,
                                 **{k:field[k] for k in ("height_kpc","box_kpc","mesh")}))
    def key(row):
        return tuple(float(row.get(k) or 0) for k in ("tolerance_dex","height_kpc","box_kpc","mesh")) + (
            row["anchor"], row["covariance"])
    old = {}
    for folder in ("ngc7793_bend_data_1749720","ddo154_force_grid_1749719"):
        with (root/folder/"same_halo.csv").open() as stream:
            for row in csv.DictReader(stream):
                old[key(row)] = float(row["sampled_max_bend_share"])
    if len(old)!=40 or len(rows)!=72:
        raise ValueError("Incomplete pilot coverage")
    for row in rows:
        if row.get("tracer") != "circular":
            np.testing.assert_allclose(row["bend_in_shape"]["sample_max"], old.pop(key(row)), rtol=1e-8, atol=1e-12)
    if old:
        raise ValueError("Missing archival comparison")
    with open("curvature.json","x") as stream:
        json.dump(rows, stream, indent=2, allow_nan=False)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--locations", action="store_true")
    main(parser.parse_args().locations)
