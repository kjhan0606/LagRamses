"""Measure whether high-density gas occupies the same parent cells at matched epochs."""

import argparse
import json
from pathlib import Path

import numpy as np

from g434_matched_density import N, grafic_density, snapshot_density
from g434_matched_thermal import refmap


def high_density(field, fraction):
    cutoff = np.quantile(field, 1-fraction, method="inverted_cdf")
    return field >= cutoff


def relation(left, right, coords, box_kpc):
    offset = coords[left.argmax()] - coords[right.argmax()]
    offset = (offset+N//2) % N - N//2
    correlation = float(np.corrcoef(left, right)[0, 1])
    rows = []
    for fraction in (.01, .05, .10):
        a, b = (high_density(field, fraction) for field in (left, right))
        union = int(np.count_nonzero(a | b))
        overlap = int(np.count_nonzero(a & b))
        counts = [int(a.sum()), int(b.sum())]
        rows.append(dict(requested_top_fraction=fraction, counts=counts, shared_cells=overlap,
                         overlap_over_union=overlap/union, random_overlap=counts[0]*counts[1]/len(left)))
    return dict(pearson_r=correlation, rms_contrast_difference=float(np.sqrt(np.mean((left-right)**2))),
                mean_over_cosmic_baryon_mean=[float(x.mean()+1) for x in (left,right)],
                peak_over_cosmic_baryon_mean=[float(x.max()+1) for x in (left,right)],
                peak_indices=[coords[x.argmax()].tolist() for x in (left,right)],
                peak_distance_periodic_cells=float(np.linalg.norm(offset)),
                peak_distance_periodic_kpc=float(np.linalg.norm(offset)*box_kpc/N),
                high_density_intersections=rows)


def compare(standard, qumond, standard_snap, qumond_snap, target, *, newton=None):
    mask_standard, reg_standard = refmap(standard / "ic_refmap")
    mask_qumond, reg_qumond = refmap(qumond / "ic_refmap")
    np.testing.assert_array_equal(reg_standard, reg_qumond)
    np.testing.assert_array_equal(mask_standard, mask_qumond)
    mask = mask_standard.astype(bool)
    coords = np.argwhere(mask)
    if not len(coords):
        raise ValueError("Empty shared initial refinement mask")
    initial, final, headers = [], [], []
    for root, snapshot in ((standard, standard_snap), (qumond, qumond_snap)):
        ic, ic_header = grafic_density(root / "ic_deltab")
        density, header = snapshot_density(snapshot)
        for name in ("omega_m", "omega_b", "h0"):
            np.testing.assert_allclose(ic_header[name], header[name], rtol=2.e-6, atol=0)
        initial.append(ic[mask])
        final.append(density[mask])
        headers.append(header)
    for field in ("aexp", "boxlen_ini", "h0"):
        np.testing.assert_allclose(headers[0][field], headers[1][field], rtol=1.e-9, atol=0)
    np.testing.assert_allclose(headers[0]["aexp"], target, rtol=1.e-10, atol=0)
    box_kpc = headers[0]["boxlen_ini"]*100000/headers[0]["h0"]*target
    result = dict(
        aexp=target, grid=N, marked_cells=len(coords), order=["LCDM","QUMOND"],
        comoving_parent_cell_kpc=box_kpc/(N*target),
        initial_cross_history=relation(*initial, coords, box_kpc*float(reg_standard[-1])/target),
        final_cross_history=relation(*final, coords, box_kpc),
        lcdm_final_vs_initial=relation(final[0], initial[0], coords, box_kpc),
        qumond_final_vs_initial=relation(final[1], initial[1], coords, box_kpc),
    )

    if newton is not None:
        density, header = snapshot_density(newton)
        for name in ("aexp", "omega_m", "omega_b", "h0", "boxlen_ini"):
            np.testing.assert_allclose(header[name], headers[1][name], rtol=1.e-10, atol=0)
        control = relation(density[mask], final[1], coords, box_kpc)
        result["newton_vs_qumond_fixed_initial_conditions"] = control
        result["fixed_ic_over_cross_history_rms"] = (
            control["rms_contrast_difference"]/result["final_cross_history"]["rms_contrast_difference"])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("standard_ic", "qumond_ic", "standard_snapshot", "qumond_snapshot"):
        parser.add_argument(name, type=Path)
    parser.add_argument("scale_factor", type=float)
    parser.add_argument("--newton", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.standard_ic, args.qumond_ic, args.standard_snapshot,
                             args.qumond_snapshot, args.scale_factor, newton=args.newton), indent=2, allow_nan=False))
