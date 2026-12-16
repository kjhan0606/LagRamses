"""Search for actual three-ring template coincidences at fixed registered radii."""

import argparse
import csv
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from ddo52_fixed_field import dc14_dm_v2
from ic1954_blind_ring_separation import RADII, profiles
from ngc2403_external_halo import dm_v2, halo_parameters

BOUNDS = ((-.15, .15), (-.11, .11))
KEYS = ("origin", "geometry", "mesh", "co_factor", "box_kpc")
MODE_VECTORS = {
    "absolute": np.eye(3),
    "offset": np.array([[1, -1, 0], [1, 0, -1], [0, 1, -1]]) / 2,
    "offset_and_slope": np.array([[1, -2, 1]]) / 4,
}


def read_tables(paths):
    records = profiles(paths)
    baryons = {}
    for path in paths:
        with path.open(newline="") as stream:
            for row in csv.DictReader(stream):
                if row["model"] != "newton":
                    continue
                key = (row["origin"], row["geometry"], int(row["mesh"]), float(row["co_factor"]),
                       float(row.get("box_kpc", 64.)))
                value = np.array([float(row[f"speed_{int(r)}_kms"]) for r in RADII])
                if not np.isfinite(value).all() or np.any(value <= 0):
                    raise ValueError(f"Undefined baryon speed in {key}")
                if key in baryons:
                    np.testing.assert_allclose(baryons[key], value, rtol=1e-11, atol=0)
                baryons[key] = value
    q = {case[:5]: speed for (name, case), speed in records.items() if name == "qumond"}
    if q.keys() != baryons.keys():
        raise ValueError("Missing common Newtonian and QUMOND templates")
    return records, baryons, q


def fit_case(candidates, grid, vectors, q, baryons, dark):
    signs = np.concatenate((vectors, -vectors))
    evaluated = []
    for qkey, hkey, grid_error in candidates:
        for i in np.argsort(grid_error)[:3]:
            offsets = grid[i]
            nz = q[qkey]
            b2 = baryons[hkey] ** 2

            def difference(parameters):
                return nz - np.sqrt(b2 + dark(*parameters))

            def constraints(params):
                return params[2] - signs @ difference(params[:2])

            fit = minimize(lambda p: p[2], np.r_[offsets, grid_error[i]], method="SLSQP",
                           bounds=(*BOUNDS, (0, None)), constraints={"type": "ineq", "fun": constraints},
                           options={"ftol": 1e-11, "maxiter": 100})
            for p in (offsets, np.clip(fit.x[:2], np.array(BOUNDS)[:, 0], np.array(BOUNDS)[:, 1])):
                gap = float(np.max(abs(vectors @ difference(p))))
                evaluated.append((gap, qkey, hkey, p, fit.success))
    gap, qkey, hkey, p, converged = min(evaluated, key=lambda result: result[0])
    halo = np.sqrt(baryons[hkey]**2 + dark(*p))
    delta = q[qkey] - halo
    if len(vectors) == 1:
        minmax = float(vectors[0] @ delta) * np.array([1, -1, 1])
        applied = delta - minmax
    elif np.allclose(vectors, np.eye(3)):
        applied = np.zeros(3)
    else:
        applied = np.full(3, (delta.max() + delta.min()) / 2)
    np.testing.assert_allclose(np.max(abs(delta-applied)), gap, rtol=1e-9, atol=1e-12)
    return dict(closest_feasible_max_residual_kms=gap, qumond_source=dict(zip(KEYS,qkey,strict=True)),
                halo_source=dict(zip(KEYS,hkey,strict=True)), stellar_relation_offset_dex=float(p[0]),
                concentration_offset_dex=float(p[1]), converged_local_fit=bool(converged),
                q_kms=q[qkey].tolist(), halo_kms=halo.tolist(),
                calibration_added_to_halo_kms=applied.tolist(),
                residual_kms=(delta-applied).tolist())


def run(paths, metadata):
    records, baryons, q = read_tables(paths)
    radii = np.asarray(metadata["radii_kpc"])
    np.testing.assert_array_equal(metadata["radii_arcsec"], RADII)
    np.testing.assert_allclose(radii/radii[0], RADII/RADII[0], rtol=1e-12)
    stars = metadata["stellar_msun"]
    grid = np.array(list(product(*(np.linspace(a,b,21) for a,b in BOUNDS))))
    rows = []
    geometry_pairs = sorted({key[:2] for key in q})
    setups = [("all_sources", None), ("identical_source", None),
              *(("fixed_geometry", item) for item in geometry_pairs)]
    for model in ("nfw", "dc14"):
        @lru_cache(maxsize=16384)
        def dark(stellar_offset, c_offset):
            halo = halo_parameters(stars, float(stellar_offset), float(c_offset))
            if model == "nfw":
                return dm_v2(radii, *halo)
            speed_sq, meta = dc14_dm_v2(radii, stars, *halo)
            outer = meta["dc14_r92p8c_kpc"]
            if radii[0] <= .01*outer or radii[-1] >= outer:
                raise ValueError("Outside registered DC14 aperture")
            return speed_sq

        dark_grid = np.array([dark(*p) for p in grid])
        archived = 0
        for (name, key), speed in records.items():
            if name == model:
                np.testing.assert_allclose(np.sqrt(baryons[key[:5]]**2+dark(*key[5:])), speed, rtol=5e-12, atol=0)
                archived += 1
        if archived != 9*len(baryons):
            raise ValueError("Incomplete discrete halo set")
        evaluated_halos = {key: np.sqrt(speed**2+dark_grid) for key, speed in baryons.items()}
        for scope, geometry in setups:
            pairs = [(a,b) for a,b in product(q,baryons)
                     if (scope == "all_sources" or scope == "identical_source" and a == b
                         or scope == "fixed_geometry" and a[:2] == geometry == b[:2])]
            for correction, vectors in MODE_VECTORS.items():
                candidates = [(a,b,np.max(abs((q[a]-evaluated_halos[b]) @ vectors.T),axis=1)) for a,b in pairs]
                candidates.sort(key=lambda item: item[2].min())
                result = fit_case(candidates[:8], grid, vectors, q, baryons, dark)
                rows.append(dict(model=model, scope=scope, geometry=geometry, calibration=correction,
                                 possible_source_pairs=len(pairs), grid_minimum_kms=float(candidates[0][2].min()),
                                 **result))
    return dict(radii_arcsec=RADII.tolist(), radii_kpc=radii.tolist(), stellar_msun=stars,
                halo_offset_bounds_dex=BOUNDS, models_per_family=len(q),
                search="21 x 21 grid, then bounded local optimization of eight source pairs and three starts per pair. "
                       "All positive minima are feasible upper bounds, not certified global separation.",
                results=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", nargs=2, type=Path)
    parser.add_argument("--metadata", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.tables, json.loads(args.metadata.read_text())), indent=2, allow_nan=False))
