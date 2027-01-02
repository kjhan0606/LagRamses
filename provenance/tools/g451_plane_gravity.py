"""Matched ring medians in G451, including homogeneous gravitational deceleration."""
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
from pathlib import Path

import numpy as np

from ramses_snapshot_units import M_PER_KPC, expansion_kinematics
from zoom_paired_ages import read_info

MODELS = ("l", "q")
RADII = np.array([8., 12., 16.])
STAGES = ("step621", "z39")


def fields(pec, h, inward):
    """Axes are model, radius, plane and azimuth rule. The inward direction is positive."""
    h, inward = np.asarray(h), np.asarray(inward)
    if (pec.ndim != 4 or pec.shape[:2] != (2, 3) or pec.shape[-1] != 3
            or h.shape != (2,) or inward.shape != (2,) or np.any(h <= 0)
            or not all(np.isfinite(v).all() for v in (pec, h, inward))):
        raise ValueError("Unexpected acceleration or background")
    scale = (1000*h[:, None])**2 * RADII / M_PER_KPC
    # -(a''/a)R is constant around each ring and hence commutes with the median.
    rel = pec + (inward[:, None]*RADII)[:, :, None, None]
    return rel, rel / scale[:, :, None, None]


def fraction(mask, ok, w):
    """Require the same plane to pass every radius. Never renormalise by coverage."""
    return dict(full=float(w[ok & mask[:, :, 0].all(axis=0)].sum()),
                stable=float(w[ok & mask.all(axis=(0, 2))].sum()))


def summarize(pec, resolved, weights, h, inward):
    rel, ratio = fields(pec, h, inward)
    if (resolved.shape != pec.shape[:-1] or resolved.dtype != bool or
            weights.shape != (pec.shape[2],) or not (weights > 0).all()):
        raise ValueError("Invalid weights or resolution flags")
    np.testing.assert_allclose(weights.sum(), 1., rtol=0, atol=1.e-14)
    ok = resolved.all(axis=(0, 1))
    if not ok.any():
        raise ValueError("No jointly resolved planes")
    flags = {}
    for key, (l, q) in (("pec", pec), ("rel", rel)):
        flags[key+"_opposite"] = ((l > 0) & (q < 0)) | ((l < 0) & (q > 0))
        flags[key+"_l_in_q_out"] = (l > 0) & (q < 0)
        flags[key+"_both_in"] = (l > 0) & (q > 0)
        flags[key+"_both_out"] = (l < 0) & (q < 0)
    flags["rel_l_gt_q"] = rel[0] > rel[1]
    flags["normalized_l_gt_q"] = ratio[0] > ratio[1]
    flags["normalized_l_lt_q"] = ratio[0] < ratio[1]
    def bounds(v):
        return [float(v.min()), float(v.max())]
    ranges = {}
    for i, radius in enumerate(RADII):
        ranges[str(int(radius))] = {
            m: dict(pec_m_s2=bounds(pec[k, i, ok, 0]), rel_m_s2=bounds(rel[k, i, ok, 0]),
                    rel_over_H2R=bounds(ratio[k, i, ok, 0]),
                    rel_over_H2R_all_rules=bounds(ratio[k, i, ok]))
            for k, m in enumerate(MODELS)}
    return dict(n_planes=int(len(weights)), n_resolved=int(ok.sum()),
                unresolved=float(weights[~ok].sum()), ranges=ranges,
                joint={name: fraction(mask, ok, weights) for name, mask in flags.items()})


def epoch(stage):
    root = Path(stage)
    report = json.loads((root/"report.json").read_text())["models"]
    spheres = json.loads((root/"measurements.json").read_text())["spheres"]
    reference = json.loads(Path("reference.json").read_text())["runs"]
    with np.load(root/"samples.npz", allow_pickle=False) as data:
        v, ok, w = (data[k] for k in ("acceleration_m_s2", "resolved", "weights"))
        np.testing.assert_array_equal(data["radii_kpc"], RADII)
        np.testing.assert_array_equal(w[:2], [0., 0.])
        if v.shape != (2, 2, 3, 722, 3) or ok.shape != v.shape[:-1] or w.shape != (722,):
            raise ValueError("Expected both centres and two complete angular grids")
        separation = np.diff(data["centres"], axis=0)[0]
    h, coeff, checked = [], [], []
    for i, m in enumerate(MODELS):
        info = read_info(root/(m+".info"))
        a = info["aexp"]
        np.testing.assert_allclose(a, report[m]["aexp"], rtol=2e-12, atol=0.)
        np.testing.assert_equal(info["nstep_coarse"], report[m]["step"])
        rate, bg = expansion_kinematics(a, info["H0"], info["omega_m"], info["omega_l"], info["omega_k"])
        np.testing.assert_allclose(rate, spheres[m]["H_kms_per_kpc"], rtol=2e-12, atol=0.)
        h.append(rate)
        coeff.append(bg)
        if stage == "z39" and m == "l":
            continue  # No earlier single-plane benchmark for this snapshot.
        label = ("lcdm" if m == "l" else "qumond") + ("_z39" if stage == "z39" else "_z48.982")
        row, = [r for r in reference[label]["rings"] if r["radius_proper_kpc"] == RADII[0]]
        pec = v[i, i, 0, i, 1]  # native spin and even 64-ray rule
        np.testing.assert_allclose([pec, bg*RADII[0], pec+bg*RADII[0]],
                                   [row[k+"_inward_m_s2"] for k in ("peculiar", "background", "relative_gravity")],
                                   rtol=1e-8, atol=1e-24)
        checked.append(label)
    np.testing.assert_allclose(report["l"]["aexp"], report["q"]["aexp"], rtol=2e-12, atol=0.)
    if not np.isfinite(separation).all() or not np.any(separation):
        raise ValueError("Expected distinct finite centres")
    sites = {}
    for i, m in enumerate(MODELS):
        sites[m] = {str(sl.stop-sl.start): summarize(v[:, i, :, sl], ok[:, i, :, sl], w[sl], h, coeff)
                    for sl in (slice(2, 146), slice(146, 722))}
    return dict(redshift=1/report["l"]["aexp"]-1, h_km_s_kpc=h,
                inward_background_m_s2_per_kpc=coeff, checked=checked, sites=sites)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2, mp_context=multiprocessing.get_context("spawn")) as pool:
        result = dict(zip(STAGES, pool.map(epoch, STAGES), strict=True))
    print(json.dumps(result, indent=2, allow_nan=False))
