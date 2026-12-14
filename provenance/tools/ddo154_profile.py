"""Compare observed DDO 154 profiles on the seven fixed pilot rings."""
import hashlib
import json

import numpy as np

from ddo154_pressure_bends import profile
from rar_continuous_halo import bound, design, dm_v2, sensitivity, transforms


def scores(r, b, q, w, group, v, covs, cells=128):
    """Give the NFW family the benefit of fitting each metric to the observations."""
    masses = [case["dmo_m200c_msun"] for case in group]
    domain = min(masses), max(masses)
    nominal, = [c for c in group if c["stellar_offset_dex"] == c["concentration_offset_dex"] == 0]
    n = np.sqrt(b + dm_v2(r, nominal["dmo_m200c_msun"], nominal["r200c_kpc"], nominal["c200c"]))
    if not all(np.isfinite(x).all() and np.all(x > 0) for x in (v, q, n)):
        raise ValueError("Invalid speed")
    # The target argument in bound is now observed speed, not a QUMOND prediction.
    opt = bound(r, b, v, w, domain, cells=cells, covariances=covs)["conditional_distances"]
    result = {}
    for label, cov in covs.items():
        result[label] = {}
        for key, t in transforms(w, cov).items():
            dq, dn = (float(np.linalg.norm(t @ (2*np.log10(v/x)))) for x in (q, n))
            row = opt[label][key]
            if row["lower"] > dn + 1.e-9:
                raise ValueError("Nominal halo outside numerical bounds")
            result[label][key] = dict(qumond=dq, nominal_nfw=dn, fitted_nfw=row,
                                      fitted_nfw_minus_qumond=[row["lower"]-dq, row["upper"]-dq])
    return result


def observations(sampled, table):
    r, v, e = sampled
    radius, vr, er, vc, ec = profile(table)
    idx = np.searchsorted(r, radius)
    np.testing.assert_allclose(r[idx], radius, atol=1.e-12, rtol=0)
    cb = sensitivity(radius, v[idx], e[idx])
    circular = sensitivity(radius, vc, ec)
    return idx, dict(cb1989=(v[idx], cb), circular=(vc, circular),
                     rotation=(vr, sensitivity(radius, vr, er)),
                     rotation_fixed_cov=(vr, circular))


def run(folder, sampled, fields, anchors, report):
    path = folder/"inputs/iorio.txt"
    if hashlib.sha256(path.read_bytes()).hexdigest() != "203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853":
        raise ValueError("Changed Iorio table")
    idx, cases = observations(sampled, np.loadtxt(path))
    r = sampled[0][idx]
    scan, = [s for s in report["common"] if s["tolerance_dex"] == .05]
    w = design(r, scan["common_pairs"], balance=True)
    if w.shape != (2,7) or np.linalg.matrix_rank(w) != 2 or not np.all(np.any(w != 0, axis=0)):
        raise ValueError("Unexpected pilot design")
    out = []
    for (h,(box,mesh)),(vb,vq) in fields.items():
        b, q = vb[idx]**2, vq[idx]
        fits = {name: {anchor: scores(r,b,q,w,group,v,covs) for anchor,group in anchors.items()}
                for name,(v,covs) in cases.items()}
        out.append(dict(height_kpc=h, box_kpc=box, mesh=mesh, baryon_kms=vb.tolist(),
                        qumond_kms=vq.tolist(), scores=fits))
    if len(out) != 8:
        raise ValueError("Missing grid")
    data = dict(field_radii_kpc=sampled[0].tolist(), scored_indices=idx.tolist(), weights=w.tolist(),
                observations={k: dict(speed_kms=v.tolist(), cov_dex2={n:x.tolist() for n,x in covs.items()})
                              for k,(v,covs) in cases.items()}, settings=out)
    with (folder/"profile.json").open("x") as f:
        json.dump(data, f, allow_nan=False, indent=2)
