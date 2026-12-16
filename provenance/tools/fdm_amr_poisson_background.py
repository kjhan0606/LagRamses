"""Infer the density removed by Poisson from saved cell-centred potentials."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.ndimage import binary_erosion

from fdm_amr_seed_phase_control import snapshot
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates
from rar_zoom_source import CHILD, fdm_layout


def level_fields(handle, level):
    group = handle[f"amr/level_{level}"]
    centres = np.column_stack([group[f"xg_{axis}"][:] for axis in (1, 2, 3)])
    parent = grid_parent_coordinates(centres, level)
    if len(np.unique(parent, axis=0)) != len(parent):
        raise ValueError("Duplicate grids in AMR level")
    idx = tuple((2*parent[:, None, :]+CHILD).reshape(-1, 3).T)
    n = 2**level
    result = {}
    gravity = handle[f"gravity/level_{level}"]
    wave = gravity["psi_re"][:]**2 + gravity["psi_im"][:]**2
    gas = handle[f"hydro/level_{level}/uold_1"][:]
    for key, vals in (("gas", gas), ("wave", wave), ("phi", gravity["phi"][:])):
        array = np.full((n,)*3, np.nan)
        array[idx] = vals
        result[key] = array
    return result


def laplacian(phi):
    return (sum(np.roll(phi, shift, axis=axis) for axis in range(3) for shift in (-1, 1))
            - 6*phi)*len(phi)**2


def field_stats(values):
    if not len(values) or not np.isfinite(values).all():
        raise ValueError("Invalid interior diagnostic")
    return dict(count=len(values), mean=float(values.mean()), std=float(values.std()),
                p05=float(np.quantile(values, .05)), p95=float(np.quantile(values, .95)))


def read(path):
    with h5py.File(path, "r") as h:
        attrs = h["header"].attrs
        fields = {key: attrs[key].item() for key in ("aexp", "omega_m", "boxlen", "nstep_coarse",
                                                   "levelmin", "nlevelmax", "nboundary")}
        if (fields["nboundary"], fields["boxlen"]) != (0, 1.):
            raise ValueError("Expected a periodic unit box")
        if fdm_layout(path, h)["first_wave_level"] != 0 or "particles" in h:
            raise ValueError("Expected only gas and the FDM wave")
        return fields, level_fields(h, int(fields["nlevelmax"]))


def measure(paths):
    states = {name: tuple(read(snapshot(run, epoch)) for epoch in (1, 2))
              for name, run in paths.items()}
    u0, u1 = states["uniform"]
    fine = np.isfinite(states["repeated"][1][1]["phi"])
    interior = binary_erosion(fine, iterations=2)
    if fine.all() or not interior.any():
        raise ValueError("The diagnostic requires a partial refined patch")
    results = {}
    for name, ((start, first), (end, final)) in states.items():
        for header, ref in ((start, u0[0]), (end, u1[0])):
            if (header["nstep_coarse"], header["nlevelmax"]) != (ref["nstep_coarse"], 7):
                raise ValueError("Models disagree on the archived step or finest level")
            np.testing.assert_allclose([header[k] for k in ("aexp", "omega_m")],
                                       [ref[k] for k in ("aexp", "omega_m")], rtol=1e-11, atol=0)
        if start["nstep_coarse"] != 0 or end["nstep_coarse"] != 13:
            raise ValueError("Wrong output timeline")
        if np.any(first["phi"][fine] != 0):
            raise ValueError("Initial snapshot unexpectedly has a solved potential")
        coefficient = 1.5*end["omega_m"]*end["aexp"]
        rhs = laplacian(final["phi"])[interior]/coefficient
        gas = final["gas"][interior]
        wave = final["wave"][interior]
        results[name] = {
            "gas": field_stats(gas), "wave": field_stats(wave), "laplacian_over_poisson_coefficient": field_stats(rhs),
            "inferred_removed_background": field_stats(gas+wave-rhs),
            "potential_rms_gauge_removed": float(final["phi"][interior].std()),
            "delta_potential_from_uniform_rms_gauge_removed": float(
                (final["phi"][interior]-u1[1]["phi"][interior]).std()),
        }
    for key in ("gas", "wave"):
        results["uniform"][f"box_mean_{key}"] = float(u1[1][key].mean())
    return results


def verify_corrected(run, measured):
    means = {}
    scopes = set()
    for line in (run/"run.log").read_text().splitlines():
        if "RAR_FDM_POISSON_BACKGROUND_V1" not in line:
            continue
        step, level, cycle, value = line.split("RAR_FDM_POISSON_BACKGROUND_V1", 1)[1].split()
        step, level, cycle, value = int(step), int(level), int(cycle), float(value)
        if level == 6:
            means[step] = value
        if level not in (6, 7) or not 0.999999 < value < 1.000001 or means.get(step) != value:
            raise ValueError(f"Inconsistent periodic FDM background in {line}")
        if cycle != 1:
            raise ValueError("Expected synchronous AMR")
        scopes.add((step, level))
    if not {(step, level) for step in range(13) for level in (6, 7)}.issubset(scopes):
        raise ValueError("Missing base or fine Poisson background records")
    inferred = measured["interpolated"]["inferred_removed_background"]
    np.testing.assert_allclose(inferred["mean"], 1, atol=2e-5, rtol=0)
    return {str(step): value for step, value in sorted(means.items())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    names = ("repeated", "interpolated", "uniform")
    for name in names:
        parser.add_argument(name, type=Path)
    parser.add_argument("--verify-corrected", action="store_true")
    args = parser.parse_args()
    measured = measure({name: getattr(args, name) for name in names})
    if args.verify_corrected:
        measured["corrected_base_means"] = verify_corrected(args.interpolated, measured)
    print(json.dumps(measured, indent=2, allow_nan=False))
