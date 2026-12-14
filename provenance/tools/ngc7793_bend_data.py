"""Retrospective balanced bends at fixed stellar M/L in the compiled NGC 7793 pilot."""
import hashlib
import json
from pathlib import Path

import numpy as np

from ngc2403_bend_data import observation
from ngc2403_external_halo import dm_v2
from ngc7793_outer_holdout import read_inputs
from rar_continuous_halo import continuous, sensitivity
from rar_shared_ring_box import shared_box
from rar_zoom_equal_gbar import design, STRIDES

HALO_HASH = "a6d3c1ae3cdc05c7d69c92722493671641fa647f33880c062bbbb701fcb92717"


def select(radius, baryon2, tracer):
    r, b, labels = np.asarray(radius, float), np.asarray(baryon2, float), np.asarray(tracer)
    if (r.ndim != 1 or b.shape != r.shape or labels.shape != r.shape or not np.isfinite([r,b]).all()
            or not np.all(r > 0) or not np.all(np.diff(r) > 0) or not np.all(b > 0)):
        raise ValueError("Invalid input profiles")
    rows = []
    for stride in STRIDES:
        windows = []
        for i in range(len(r)-2*stride):
            idx = i + stride*np.arange(3)
            span = r[idx[-1]] - r[i]
            if r[i] >= 1 and .5-1e-12 <= span <= 4+1e-12 and min(b[idx]) >= 100:
                windows.append(idx)
        for inner in windows:
            for outer in windows:
                if outer[0] <= inner[-1]:
                    continue
                j, k = inner[1], outer[1]
                offset = np.log10((b[k]/r[k])/(b[j]/r[j]))
                # Reject a tracer transition anywhere in the full pair span.
                block = labels[inner[0]:outer[-1]+1]
                rows.append(dict(stride=stride, inner_kpc=r[inner].tolist(), outer_kpc=r[outer].tolist(),
                                 offset_dex=float(offset), tracer=str(block[0]) if np.all(block==block[0]) else None))
    return rows


def compare(r, b, labels, q, halos, v, err):
    rows = select(r,b,labels)
    same = [p for p in rows if p["tracer"] is not None]
    scan = []
    for tol in (.03,.05):
        passed = [p for p in rows if abs(p["offset_dex"]) <= tol+1e-14]
        pairs = [p for p in passed if p["tracer"] is not None]
        matrix = design(r,pairs,balance=True)
        out = []
        for p, w in zip(pairs,matrix,strict=True):
            idx = w != 0
            obs = observation(v[idx],err[idx],radius=r[idx],weights=w[idx])
            qm = float(2*w@np.log10(q))
            nfw = 2*np.log10(halos)@w
            out.append(dict(**p, observation=obs, qumond_dex=qm, nfw_dex=nfw.tolist(),
                            qumond_minus_nfw_dex=(qm-nfw).tolist()))
        scan.append(dict(tolerance_dex=tol, rejected_mixed=len(passed)-len(pairs), pairs=out,
                         rank=int(np.linalg.matrix_rank(matrix)) if pairs else 0))
    return dict(eligible=len(rows), single_tracer=len(same),
                minimum_single_tracer_dex=min((abs(p["offset_dex"]) for p in same),default=None), scan=scan)


def main():
    root = Path(__file__).resolve().parents[1]/"results"
    path = root/"ngc7793_photometric_halo_20261203/summary.json"
    if hashlib.sha256(path.read_bytes()).hexdigest() != HALO_HASH:
        raise ValueError("Changed photometric halo archive")
    ref = json.loads(path.read_text())
    r, _, b, q, data, _, hashes = read_inputs(Path(
        "/gpfs/kjhan/RAR_QUMOND/analysis/ngc7793_compiled512_nfw_holdout_1273169"))
    if any(ref["inputs_sha256"][key] != digest for key,digest in hashes.items()):
        raise ValueError("Unexpected field or tracer provenance")
    idx = np.searchsorted(r,ref["outer_force_radii_kpc"])
    np.testing.assert_array_equal(r[idx],ref["outer_force_radii_kpc"])
    np.testing.assert_allclose(q[idx],ref["qumond"]["speed_km_s"],rtol=1e-12)
    cases, speeds = [], []
    for anchor, group in ref["nfw_plus_baryons"].items():
        for m in group:
            speed = np.sqrt(b+dm_v2(r,m["dmo_m200c_msun"],m["r200c_kpc"],m["c200c"]))
            np.testing.assert_allclose(speed[idx],m["speed_km_s"],rtol=1e-12)
            cases.append([anchor,m["stellar_offset_dex"],m["concentration_offset_dex"]])
            speeds.append(speed)
    if len(cases) != 18:
        raise ValueError("Incomplete halo set")
    v = np.array([d["sparc_speed_km_s"] for d in data])
    err = np.array([d["shared_quoted_error_km_s"] for d in data])
    result = compare(r,b,[d["source"] for d in data],q,np.array(speeds),v,err)
    for scan in result["scan"]:
        scan["shared_box"] = shared_box(scan["pairs"])
        scan["continuous_halo"] = continuous(r,b,q,scan["pairs"],ref["nfw_plus_baryons"],
                                             covariances=sensitivity(r,v,err))
    result.update(halo_order=cases, hashes=hashes, halo_sha256=HALO_HASH, stellar_ml=.5,
                  scope="Retrospective fixed-source pilot. Overlapping pairs and marginal errors only.")
    with open("bends.json","x") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)


if __name__ == "__main__":
    main()
