"""Bound deviations from a power-law speed ratio at the DDO 154 radii."""
import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


def fit_profile(theta, model, target, error, scale_only):
    # At residual width t each ring gives an interval for log(A) + b log(R/R0).
    pivot = np.exp(np.mean(np.log(theta)))
    u = np.log(theta / pivot)
    i, j, k = np.array(list(combinations(range(len(u)), 3))).T
    w = (u[j] - u[i]) / (u[k] - u[i])
    adjacent = (j == i+1) & (k == j+1)
    upper = scale_only + 1.e-9
    if np.any(target <= upper * error):
        raise ValueError("Log interval includes zero speed")

    def intervals(t):
        return np.log((target-t*error)/model), np.log((target+t*error)/model)

    def gaps(t):
        lo, hi = intervals(t)
        return np.maximum(lo[j] - ((1-w)*hi[i] + w*hi[k]),
                          (1-w)*lo[i] + w*lo[k] - hi[j])

    def threshold(subset):
        def largest(t):
            return np.max(gaps(t)[subset])
        if largest(0) < 1.e-14:
            return 0.
        return brentq(largest, 0., upper, xtol=1.e-12)

    t = threshold(slice(None))
    local = threshold(adjacent)
    # Construct a single line that satisfies all 13 intervals. The limiting
    # triple gives the lower bound. This explicit line verifies attainability.
    lo, hi = intervals(t + 1.e-11)
    left, right = np.triu_indices(len(u), 1)
    du = u[right] - u[left]
    slope = .5 * (np.max((lo[right]-hi[left])/du) + np.min((hi[right]-lo[left])/du))
    intercept = .5 * (np.max(lo - slope*u) + np.min(hi - slope*u))
    predicted = model*np.exp(intercept + slope*u)
    np.testing.assert_allclose(np.max(abs(predicted-target)/error), t, atol=1.e-8, rtol=0)
    if local > t + 1.e-9 or t > scale_only + 1.e-9:
        raise ValueError("Triplet and global residuals are inconsistent")
    global_index = np.argmax(gaps(t))
    local_index = np.flatnonzero(adjacent)[np.argmax(gaps(local)[adjacent])]
    def triplet(idx):
        return "/".join(str(int(theta[index[idx]])) for index in (i,j,k))
    return dict(r0_arcsec=pivot, multiplier=np.exp(intercept), slope=slope,
                scale_only_widths=scale_only, scale_and_slope_widths=t,
                global_triplet_arcsec=triplet(global_index), worst_adjacent_widths=local,
                adjacent_triplet_arcsec=triplet(local_index))


def main():
    data = np.genfromtxt("rings.csv", delimiter=",", names=True)
    with open("scores.csv", newline="") as stream:
        scores = list(csv.DictReader(stream))
    cases = [("qumond_kms","QUMOND",""), ("rational_bimond_kms","rational_BIMOND",""),
             ("nfw_sparc_kms","NFW_plus_baryons","sparc_m_l_0p5"),
             ("nfw_zhang_kms","NFW_plus_baryons","zhang_photometry")]
    rows = []
    for box,mesh in sorted(set(zip(data["box_kpc"], data["mesh"]))):
        d = np.sort(data[(data["box_kpc"]==box) & (data["mesh"]==mesh)], order="arcsec")
        np.testing.assert_array_equal(d["arcsec"], np.arange(120,301,15))
        for column, model, anchor in cases:
            for reference, ref_col in (("observed","observed_kms"),("QUMOND","qumond_kms")):
                if model == reference:
                    continue
                (source,) = (s for s in scores if float(s["box_kpc"])==box and int(s["mesh"])==mesh
                             and s["scaled_profile"]==model and s["reference"]==reference and s["anchor"]==anchor
                             and all(float(s[key] or 0)==0 for key in ("stellar_offset_dex","concentration_offset_dex")))
                rows.append(dict(box_kpc=box, mesh=int(mesh), model=model, anchor=anchor, reference=reference,
                                 **fit_profile(d["arcsec"],d[column],d[ref_col],d["uncertainty_kms"],
                                               float(source["shape_max_widths"]))))
    with Path("slopes.csv").open("x", newline="") as stream:
        table = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


if __name__ == "__main__":
    main()
