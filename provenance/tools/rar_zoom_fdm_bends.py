"""Fixed-source FDM and QUMOND bends on four aligned periodic cutouts."""
import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ngc2403_radial_contrast import STRIDES, contrast_weights
from rar_zoom_equal_gbar import design
from rar_zoom_source import extract, forces


CASES = ("base", "wide", "fine", "wide_fine")
FIELDS = ("baryon", "qumond", "fdm")


def paired(radii, cases, tolerance_dex):
    r = np.asarray(radii, float)
    if (r.ndim != 1 or len(r) < 6 or not np.isfinite(r).all() or r[0] <= 0
            or np.any(np.diff(r) <= 0) or not 0 <= tolerance_dex < np.inf):
        raise ValueError("Need six ordered positive radii and a finite nonnegative tolerance")
    g = np.array([[cases[key]["fields"][name]["median_m_s2"] for name in FIELDS] for key in CASES])
    if g.shape != (4, 3, len(r)) or not np.isfinite(g).all():
        raise ValueError("Incomplete FDM force profiles")
    counts = dict(candidates=0, nonpositive_center=0, outside_tolerance=0, matched=0, unsupported_force=0)
    rows = []
    for stride in STRIDES:
        triples, _ = contrast_weights(np.log10(r), stride)
        for a, b in combinations(triples, 2):
            if a[-1] >= b[0]:
                continue
            counts["candidates"] += 1
            centers = g[:, 0, [a[1], b[1]]]
            if np.any(centers <= 0):
                counts["nonpositive_center"] += 1
                continue
            offsets = np.diff(np.log10(centers), axis=1).ravel()
            if np.max(abs(offsets)) > tolerance_dex + 1.e-14:
                counts["outside_tolerance"] += 1
                continue
            counts["matched"] += 1
            row = dict(stride=stride, inner_kpc=r[a].tolist(), outer_kpc=r[b].tolist(),
                       outer_minus_inner_gbar_dex=dict(zip(CASES, offsets.tolist())))
            rows.append(row)
            idx = np.r_[a,b]
            if np.any(g[:,:,idx] <= 0):
                counts["unsupported_force"] += 1
                row["balanced"] = None
                continue
            weights = design(r, [row], balance=True)[0,idx]
            logs = np.log10(g[:,:,idx])
            projection = logs @ weights
            scale = (abs(logs[:,1])+abs(logs[:,2])) @ abs(weights)
            floor = 64*np.finfo(float).eps*np.maximum(1.,scale)
            gap = projection[:,1] - projection[:,2]
            base, wide, fine, wide_fine = gap.tolist()
            row["balanced"] = dict(
                weights=weights.tolist(),
                bends_dex={key:dict(zip(FIELDS, v.tolist())) for key,v in zip(CASES,projection)},
                qumond_minus_fdm_dex=dict(zip(CASES, gap.tolist())),
                box_shift_dex=wide-base, mesh_shift_dex=fine-base,
                interaction_dex=(wide_fine-wide)-(fine-base),
                roundoff_floor_dex=dict(zip(CASES, floor.tolist())),
                same_nonzero_sign=None if np.any(abs(gap)<=floor) else bool(np.min(gap)>0 or np.max(gap)<0))
    return dict(counts=counts, pairs=rows, tolerance_dex=tolerance_dex)


def compare(snapshot, center, level, mesh, radii, normal, major, tolerance_dex):
    if not 1 <= level < 22 or not 8 <= mesh <= 2**(level-1) or mesh%2:
        raise ValueError("Need space for a double-width FDM box and a finer mesh")
    def stamp():
        stat = snapshot.stat()
        return stat.st_ino, stat.st_size, stat.st_mtime_ns
    before = stamp()
    cases = {}
    for name, lev, n in zip(CASES, (level,level,level+1,level+1), (mesh,2*mesh,2*mesh,4*mesh)):
        b,d,meta = extract(snapshot,center,lev,n,anchor_level=level,fdm=True)
        cases[name] = forces(b,d,meta,radii,normal,major)
        del b,d
        base = cases["base"]["source"]
        for key in ("wave","scale_factor","time_seconds","physical_box_kpc","unit_source"):
            if base[key] != meta[key]:
                raise ValueError(f"Changed FDM source metadata: {key}")
        start = (np.asarray(base["start"])+mesh//2)*2**(lev-level)-n//2
        np.testing.assert_array_equal(meta["start"], start)
        if lev > level:
            parent = cases["wide" if name=="wide_fine" else "base"]["source"]
            for family,mass in parent["mass_msun"].items():
                np.testing.assert_allclose(meta["mass_msun"][family],mass,rtol=1.e-11,atol=0.)
    if stamp() != before:
        raise ValueError("Snapshot changed during extraction")
    return dict(cases=cases, **paired(radii,cases,tolerance_dex),
                scope="Stored sources only. Native wave and gas clock alignment unverified.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("snapshot", type=Path)
    cli.add_argument("output", type=Path)
    for arg in ("center","normal","major"):
        cli.add_argument("--"+arg, type=float, nargs=3, required=True)
    for arg in ("level","mesh"):
        cli.add_argument("--"+arg, type=int, required=True)
    cli.add_argument("--radii-kpc", type=float, nargs="+", required=True)
    cli.add_argument("--tolerance-dex", type=float, required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    report = compare(args.snapshot,args.center,args.level,args.mesh,args.radii_kpc,
                     args.normal,args.major,args.tolerance_dex)
    payload = json.dumps(report, allow_nan=False, indent=2)
    with args.output.open("x") as stream:
        stream.write(payload)
