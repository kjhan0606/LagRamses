"""Compare observed DDO 154 profiles on the seven fixed pilot rings."""
import hashlib
import json

import numpy as np

from ddo154_pressure_bends import profile
from rar_continuous_halo import design, observed_scores as scores, sensitivity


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
