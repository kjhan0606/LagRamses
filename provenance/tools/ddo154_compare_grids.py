#!/usr/bin/env python3
"""Compare completed DDO 154 fields at matched physical mass and radii."""

import argparse
import json
from pathlib import Path

import numpy as np

from ddo154_compare_baryon_sources import acceleration_offset, read_run
from ddo154_fixed_field import GEOMETRY
from ngc2403_radial_contrast import contrast_weights


GRIDS = ((64, 256, .25), (64, 512, .125), (32, 256, .125))
PROFILES = ("star_profile_code.dat", "hi_profile_code.dat")
SPARC_FEATURE = np.array([1.97, 3.95, 5.92])


def check_source(reference, trial, reference_root, trial_root, factor):
    scaled_keys = {*GEOMETRY, "surface_density_to_code_per_msun_pc2"}
    if reference.keys() != trial.keys():
        raise ValueError("Source metadata keys changed")
    for key, value in reference.items():
        if key in scaled_keys or key == "unit_length_cm":
            scale = 1/factor if key == "unit_length_cm" else factor
            np.testing.assert_allclose(trial[key], value * scale, rtol=2e-15, atol=0,
                                       err_msg=f"Physical source mismatch for {key}")
        elif trial[key] != value:
            raise ValueError(f"Source metadata changed for {key}")
    for name in PROFILES:
        arrays = []
        for root in (reference_root, trial_root):
            with (root / name).open() as stream:
                length = int(stream.readline())
                values = np.loadtxt(stream, ndmin=2)
            if values.shape != (length, 2) or not np.isfinite(values).all():
                raise ValueError(f"Invalid source table {name} in {root}")
            arrays.append(values)
        if arrays[0].shape != arrays[1].shape:
            raise ValueError(f"Source table shape changed for {name}")
        np.testing.assert_allclose(arrays[1], arrays[0] * factor, rtol=2e-15, atol=0,
                                   err_msg=f"Physical profile changed for {name}")


def compare(roots):
    runs = [read_run(root, require_external=False) for root in roots]
    base_setup, base_source, base_curves, _ = runs[0]
    for grid, (setup, source, curves, _), root in zip(GRIDS, runs, roots):
        mesh, *identity = setup
        if (tuple(mesh[key] for key in ("box_kpc", "mesh", "dx_kpc")) != grid
                or identity != list(base_setup[1:]) or curves.keys() != base_curves.keys()):
            raise ValueError(f"Grid, binary, observations, or force cases differ in {root}")
        if root != roots[0]:
            check_source(base_source, source, roots[0], root, GRIDS[0][0]/grid[0])

    rows = []
    for key, (observed, error, speeds) in base_curves.items():
        fine, small = [run[2][key] for run in runs[1:]]
        if fine[:2] != (observed, error) or small[:2] != (observed, error):
            raise ValueError(f"Observed speed or marginal error changed at {key}")
        for model, coarse in speeds.items():
            refined, smaller_box = fine[2][model], small[2][model]
            grid_shift = refined - coarse
            box_shift = smaller_box - refined
            rows.append(dict(observation=key[0], radius_kpc=key[1], model=model,
                             vobs_km_s=observed, vobs_error_km_s=error,
                             v_64kpc256_km_s=coarse, v_64kpc512_km_s=refined, v_32kpc256_km_s=smaller_box,
                             grid_change_km_s=grid_shift, box_change_km_s=box_shift,
                             grid_change_dex=acceleration_offset(refined, coarse),
                             box_change_dex=acceleration_offset(smaller_box, refined),
                             grid_change_over_vobs_error=abs(grid_shift)/error,
                             box_change_over_vobs_error=abs(box_shift)/error))
    _, (weights,) = contrast_weights(np.log10(SPARC_FEATURE), 1)
    feature = {}
    for model in base_setup[1]:
        selection = []
        for radius in SPARC_FEATURE:
            row, = (row for row in rows if row["observation"] == "SPARC" and row["model"] == model
                    and abs(row["radius_kpc"] - radius) < 1e-8)
            selection.append(row)
        feature[model] = {
            key: float(weights @ [row[key] for row in selection])
            for key in ("grid_change_dex", "box_change_dex")
        }
    return dict(grids=[dict(box_kpc=box, mesh=n, dx_kpc=dx) for box, n, dx in GRIDS],
                products=[{name: run[3][name] for name in
                           ("rotation_curves.csv", "analysis.json", "source_contract.json", *PROFILES)}
                          for run in runs],
                scope="Two finite changes using the same source. Velocity errors are marginal.",
                sparc_feature=dict(radii_kpc=SPARC_FEATURE.tolist(), contrast_changes_dex=feature),
                radii=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coarse", type=Path, help="64 kpc, 256 cubed")
    parser.add_argument("fine", type=Path, help="64 kpc, 512 cubed")
    parser.add_argument("small_box", type=Path, help="32 kpc, 256 cubed")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = compare((args.coarse, args.fine, args.small_box))
    payload = json.dumps(report, indent=2, allow_nan=False)
    with args.output.open("x") as stream:
        stream.write(payload + "\n")
