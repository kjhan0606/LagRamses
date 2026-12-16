"""Measure the isolated effect of the initial fine FDM phase on the live force."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from check_fdm_clock import audit
from fdm_amr_composite_native import check_composite_records, snap
from fdm_amr_interface import compare_regions, regions
from fdm_amr_seed_phase import report as phase_report
from fdm_timestep_convergence import poisson_force


def snapshot(directory, index):
    return directory / f"output_{index:05d}/data_{index:05d}.h5"


def initial_contract(new, old):
    """Compare density on every saved cell, including covered coarse cells."""
    details = {}
    with h5py.File(new, "r") as actual, h5py.File(old, "r") as original:
        for level in (6, 7):
            for key in ("xg_1", "xg_2", "xg_3", "son_flag"):
                path = f"amr/level_{level}/{key}"
                np.testing.assert_array_equal(actual[path][:], original[path][:])
            g, ref = (h[f"gravity/level_{level}"] for h in (actual, original))
            wave, before = (h["psi_re"][:] + 1j*h["psi_im"][:] for h in (g, ref))
            if level == 6:
                np.testing.assert_array_equal(wave, before)
            density_error = abs(wave)**2-abs(before)**2
            np.testing.assert_allclose(density_error, 0, atol=3e-15, rtol=0)
            hydro = f"hydro/level_{level}"
            for key, dataset in original[hydro].items():
                np.testing.assert_array_equal(actual[hydro][key][:], dataset[:])
            delta = np.stack([g[f"f_{i}"][:]-ref[f"f_{i}"][:] for i in (1, 2, 3)])
            scale = np.sqrt(sum(np.mean(ref[f"f_{i}"][:]**2) for i in (1, 2, 3)))
            if scale == 0:
                np.testing.assert_array_equal(delta, 0)
                fraction = None
            else:
                fraction = float(np.sqrt(np.mean(np.sum(delta**2, axis=0)))/scale)
                if not 0 <= fraction < 1e-9:
                    raise ValueError("Phase interpolation changed the initial native gravity")
            details[level] = dict(density_error_max=float(np.max(abs(density_error))),
                                  native_force_reference_rms=float(scale),
                                  native_force_relative_rms=fraction)
    return details


def parent_clock(lines, level):
    rows = (row.split("RAR_FDM_CLOCK_V1", 1)[1].split() for row in lines
            if "RAR_FDM_CLOCK_V1" in row)
    return np.array([[float(row[i]) for i in (5, 6, 9)] for row in rows if int(row[1]) == level])


def measure(control, baseline, uniform):
    raw = {name: [snap(run, i, "uniform" if name == "uniform" else "composite_wave")
                  for i in (1, 2)] for name, run in
           (("uniform", uniform), ("repeated", baseline), ("interpolated", control))}
    u0, u1 = raw["uniform"]
    mask = raw["repeated"][0][2]
    steps = u1[3]
    for name, pair in raw.items():
        for index, (h, _, refined, step) in enumerate(pair):
            ref = raw["uniform"][index][0]
            np.testing.assert_allclose(list(h.values()), list(ref.values()), rtol=1e-11, atol=0)
            if step != (0, steps)[index]:
                raise ValueError(f"{name}: incorrect initial or final step")
            if name != "uniform":
                np.testing.assert_array_equal(refined, mask)
    np.testing.assert_allclose([u0[0]["aexp"], u1[0]["aexp"]], [float(np.float32(.01)), .0101],
                               rtol=1e-11, atol=0)
    np.testing.assert_allclose(raw["interpolated"][0][1], raw["repeated"][0][1], rtol=0, atol=3e-15)
    cell_checks = initial_contract(snapshot(control, 1), snapshot(baseline, 1))
    zone = regions(mask)
    force = {name: [poisson_force(density.sum(axis=0), header)
                    for header, density, _, _ in pair] for name, pair in raw.items()}
    initial_delta = force["interpolated"][0]-force["repeated"][0]
    initial_scale = np.linalg.norm(force["repeated"][0])
    initial_relative = float(np.linalg.norm(initial_delta)/initial_scale)
    if not 0 <= initial_relative < 1e-9:
        raise ValueError("Phase interpolation changed the initial reconstructed gravity")
    result = dict(initial_contract=cell_checks, initial_phase={}, conservation={}, force={})
    result["initial_reconstructed_force_relative_rms"] = initial_relative
    base_lines = (baseline / "run.log").read_text().splitlines()
    base_clock = parent_clock(base_lines, 6)
    for name, run in (("repeated", baseline), ("interpolated", control)):
        phase = phase_report(snapshot(run, 1), snapshot(uniform, 1))
        result["initial_phase"][name] = phase
        d0, d1 = (record[1] for record in raw[name])
        lines = (run / "run.log").read_text().splitlines()
        marker = [row.split()[-1] for row in lines if "RAR_FDM_INTERPOLATE_SEED_PHASE_V1" in row]
        if marker != ([str(phase["fine_cells"])] if name == "interpolated" else []):
            raise ValueError("Incorrect phase interpolation inventory")
        clock = audit(lines, 6, steps)
        if (not clock["matched"] or set(clock["levels"]) != {6, 7}
                or any(e["representation"] != "wave" or e["calls"] != steps
                       for e in clock["levels"].values())):
            raise ValueError("The base and fine gas/wave clocks are inconsistent")
        np.testing.assert_allclose(parent_clock(lines, 6), base_clock, atol=1e-13, rtol=1e-10)
        delta = d1-d0
        mass_change = delta.mean(axis=(1, 2, 3))
        np.testing.assert_allclose(mass_change, 0, atol=1e-10, rtol=0)
        result["conservation"][name] = check_composite_records(
            lines, base_clock[:, 2], 64, delta[1, mask].sum()/mask.size)
        result["conservation"][name]["total_mass_change"] = mass_change.tolist()
        values = force[name]
        reference = force["uniform"]
        result["force"][name] = {
            "initial": compare_regions(values[0], reference[0], zone, normalization=reference[1]),
            "final": compare_regions(values[1], reference[1], zone),
            "change": compare_regions(values[1]-values[0], reference[1]-reference[0], zone,
                                      normalization=reference[1]),
        }
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("control", type=Path)
    cli.add_argument("baseline", type=Path)
    cli.add_argument("uniform", type=Path)
    args = cli.parse_args()
    print(json.dumps(measure(args.control, args.baseline, args.uniform), indent=2, allow_nan=False))
