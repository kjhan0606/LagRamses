"""Compare local and patch-uniform covered-mass redistribution in the base FFT."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_fdm_clock import audit
from fdm_amr_interface import compare_regions, fields, regions
from fdm_timestep_convergence import poisson_force


def snapshot(run, number, case):
    return fields(run / f"output_{number:05d}/data_{number:05d}.h5", case)


def measure(root, archived, endpoint):
    reference = json.loads((archived / "controls.json").read_text())
    dt = reference["histories"]["wave64"]["parent_intervals"]
    expected_steps = len(dt)
    h0, rho0, mask, start = snapshot(archived / "wave64", 1, "all_wave")
    h1, rho_native, mask_native, end = snapshot(archived / "wave64", 2, "all_wave")
    h_hjm, rho_hjm, mask_hjm, end_hjm = snapshot(archived / "hjm_sync64", 2, "hjm_wave")
    np.testing.assert_array_equal(mask_native, mask)
    np.testing.assert_array_equal(mask_hjm, mask)
    np.testing.assert_allclose(list(h_hjm.values()), list(h1.values()), rtol=1.e-11, atol=0)
    if start != 0 or end != expected_steps or end_hjm != end:
        raise ValueError("Wrong archived initial or endpoint step")
    initial_mass = rho0.mean(axis=(1, 2, 3))
    mass_history, force, logs = {}, {}, {}
    for name in ("native_wave", "uniform_wave"):
        run = root / name
        initial, density0, m0, s0 = snapshot(run, 1, name)
        final, density1, m1, s1 = snapshot(run, 2, name)
        if (s0, s1) != (0, expected_steps):
            raise ValueError("Wrong starting or ending step in the paired run")
        np.testing.assert_array_equal(m0, mask)
        np.testing.assert_array_equal(m1, mask)
        np.testing.assert_allclose(list(initial.values()), list(h0.values()), rtol=1.e-11, atol=0)
        np.testing.assert_allclose(list(final.values()), list(h1.values()), rtol=1.e-11, atol=0)
        np.testing.assert_allclose(final["aexp"], endpoint, rtol=1.e-11, atol=0)
        np.testing.assert_allclose(density0, rho0, rtol=0, atol=3.e-12)
        if name == "native_wave":
            np.testing.assert_allclose(density1, rho_native, rtol=0, atol=3.e-12)
        lines = (run / "run.log").read_text().splitlines()
        checked = audit(lines, 6, s1)
        levels = checked["levels"]
        if (not checked["matched"] or set(levels) != {6, 7}
                or any(row["representation"] != "wave" or row["calls"] != s1 for row in levels.values())):
            raise ValueError("The all-wave solver clocks did not agree")
        clocks = [row.split("RAR_FDM_CLOCK_V1", 1)[1].split() for row in lines if "RAR_FDM_CLOCK_V1" in row]
        np.testing.assert_allclose([float(row[9]) for row in clocks if int(row[1]) == 6], dt,
                                   rtol=1.e-10, atol=1.e-13)
        delta = density1.mean(axis=(1, 2, 3)) - initial_mass
        np.testing.assert_allclose(delta, 0, rtol=0, atol=1.e-12)
        mass_history[name] = dict(total_mass_change=delta.tolist(),
                                  refined_mass_change=((density1-density0)[:, mask].sum(axis=1)/mask.size).tolist())
        force[name] = poisson_force(density1.sum(axis=0), final)
        logs[name] = lines

    native = [row.split("RAR_FDM_FFT_TRANSFER_V1", 1)[1].split()
              for row in logs["native_wave"] if "RAR_FDM_FFT_TRANSFER_V1" in row]
    uniform = [row.split("RAR_FDM_FFT_UNIFORM_V1", 1)[1].split()
               for row in logs["uniform_wave"] if "RAR_FDM_FFT_UNIFORM_V1" in row]
    if [tuple(map(int, row[:3])) for row in native] != [
            (step, 6, region) for step in range(expected_steps) for _ in (1, 2) for region in (1, 2)]:
        raise ValueError("Incomplete native half drift sequence")
    if [tuple(map(int, row[:2])) for row in uniform] != [
            (step, 6) for step in range(expected_steps) for _ in (1, 2)]:
        raise ValueError("Incomplete uniform half drift sequence")
    native_values = np.asarray([list(map(float, row[3:])) for row in native])
    uniform_values = np.asarray([list(map(float, row[2:])) for row in uniform])
    if not np.isfinite(native_values).all() or not np.isfinite(uniform_values).all():
        raise ValueError("Invalid low-level transfer record")
    half = np.asarray(dt)/2
    np.testing.assert_allclose(native_values[:, 0], np.repeat(half, 4), rtol=1.e-13, atol=0)
    np.testing.assert_allclose(uniform_values[:, 0], np.repeat(half, 2), rtol=1.e-13, atol=0)
    old_parent, old_child, target, actual, signed, unsigned = uniform_values[:, 1:].T
    np.testing.assert_allclose(old_parent, old_child, atol=1.e-12, rtol=0)
    np.testing.assert_allclose(target, actual, atol=1.e-12, rtol=0)
    np.testing.assert_allclose(signed, 0, atol=1.e-12, rtol=0)
    first_native_gain = float(native_values[:2, 2].sum())
    np.testing.assert_allclose(target[0]-old_child[0], first_native_gain, atol=1.e-14, rtol=0)
    if not unsigned[0] > 0:
        raise ValueError("First-drift redistribution must be nontrivial")

    force["hjm_wave"] = poisson_force(rho_hjm.sum(axis=0), h_hjm)
    masks = regions(mask)
    reference_norms = reference["comparisons"]["full"]["synchronous_solver64"]["final_force"]
    report = {}
    for lhs, rhs in (("uniform_wave", "native_wave"), ("native_wave", "hjm_wave"), ("uniform_wave", "hjm_wave")):
        values = compare_regions(force[lhs], force[rhs], masks)
        for region, row in values.items():
            row["delta_over_finest_wave_final"] = row["delta_rms_code"]/reference_norms[region]["reference_rms_code"]
        report[f"{lhs}_minus_{rhs}"] = values
    return dict(endpoint=endpoint, parent_steps=expected_steps, mass_history=mass_history,
                final_force=report, first_native_gain=first_native_gain,
                first_uniform_gain=float(actual[0]-old_child[0]), first_l1_redistribution=float(unsigned[0]),
                cumulative_l1_redistribution=float(unsigned.sum()),
                maximum_uniform_patch_mass_residual=float(abs(actual-target).max()),
                native_transfer=native, uniform_transfer=uniform)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("archived", type=Path)
    cli.add_argument("endpoint", type=float)
    args = cli.parse_args()
    print(json.dumps(measure(args.root, args.archived, args.endpoint), indent=2, allow_nan=False))
