"""DDO 154 six-ring contrasts on the original angular sampling at 4.04 Mpc."""
import hashlib
from itertools import product

import numpy as np

from ngc2403_external_halo import dm_v2
from ngc7793_bend_data import compare
from rar_continuous_halo import continuous, sensitivity
from rar_shared_ring_box import shared_box
from rar_zoom_equal_gbar import design


def sample(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != "27a5483c8cd14008c8ebdb0a0f5818c85f79e0077852e0fd0937cec9f2c98e8f":
        raise ValueError("Unexpected CB1989 table")
    angle, v, err = np.loadtxt(path, delimiter=",", skiprows=1).T
    np.testing.assert_array_equal(angle, np.arange(30,391,30))
    # Preserve the original index spacing. Only rings at or beyond 1 kpc enter the design.
    r = angle*4040*np.pi/648000
    keep = r >= 1
    return r[keep], v[keep], err[keep]


def joint(rows, r, grids):
    expected = set(product((.2,.65), grids))
    if len(rows) != len(expected) or set(rows) != expected:
        raise ValueError("Incomplete DDO 154 grid")
    result = []
    for tol in (.03,.05):
        indexed = []
        for record in rows.values():
            scan, = [s for s in record["scan"] if s["tolerance_dex"] == tol]
            indexed.append({(p["stride"], *p["inner_kpc"], *p["outer_kpc"]): p for p in scan["pairs"]})
        common = set.intersection(*map(set,indexed))
        pairs = []
        for key in sorted(common):
            cases = [lookup[key] for lookup in indexed]
            first = cases[0]
            if any(c["observation"] != first["observation"] for c in cases):
                raise ValueError("Observation changed between grid settings")
            gaps = np.array([c["qumond_minus_nfw_dex"] for c in cases])
            if gaps.shape != (len(expected),18) or not np.isfinite(gaps).all():
                raise ValueError("Incomplete halo contrasts")
            pairs.append(dict(stride=key[0],inner_kpc=first["inner_kpc"],outer_kpc=first["outer_kpc"],
                              max_abs_offset_dex=max(abs(c["offset_dex"]) for c in cases),
                              min_gap_by_halo_dex=gaps.min(axis=0).tolist(),
                              max_gap_by_halo_dex=gaps.max(axis=0).tolist(),
                              same_sign_all=bool(gaps.min()>1e-13 or gaps.max() < -1e-13)))
        rank = int(np.linalg.matrix_rank(design(r,pairs,balance=True))) if pairs else 0
        fits = []
        if common:
            for (height,(box,mesh)),lookup in zip(rows,indexed,strict=True):
                fits.append(dict(height_kpc=height,box_kpc=box,mesh=mesh,
                                 shared_box=shared_box([lookup[k] for k in sorted(common)])))
        result.append(dict(shared_box_by_setting=fits,tolerance_dex=tol, union_count=len(set.union(*map(set,indexed))),
                           common_pairs=pairs, rank=rank))
    return result


def analyze(sampled, fields, anchors, grids):
    r, v, err = sampled
    halos = [(name,case) for name, group in anchors.items() for case in group]
    dark = np.array([dm_v2(r,c["dmo_m200c_msun"],c["r200c_kpc"],c["c200c"]) for _,c in halos])
    rows = {}
    for key,(vb,vq) in fields.items():
        rows[key] = compare(r,vb**2,["CB1989"]*len(r),vq,np.sqrt(vb**2+dark),v,err)
    scans = joint(rows,r,grids)
    for scan in scans:
        for setting in scan["shared_box_by_setting"]:
            vb,vq = fields[setting["height_kpc"],(setting["box_kpc"],setting["mesh"])]
            setting["continuous_halo"] = continuous(r,vb**2,vq,scan["common_pairs"],anchors,
                                                     covariances=sensitivity(r,v,err))
    return dict(scope="Angular radii only. Fixed stellar M/L 0.5. Reference fields, no AMR accuracy inference.",
                radii_kpc=r.tolist(), halo_order=[[name,c["stellar_offset_dex"],c["concentration_offset_dex"]]
                                                 for name,c in halos],
                settings=[dict(height_kpc=h,box_kpc=l,mesh=n,bends=row) for (h,(l,n)),row in rows.items()],
                common=scans)
