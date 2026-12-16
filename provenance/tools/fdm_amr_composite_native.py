"""Validate the native composite DKD against archived matched reference fields."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_fdm_clock import audit
from fdm_amr_interface import compare_regions, fields, regions
from fdm_timestep_convergence import poisson_force


def snap(run, index, label):
    return fields(run / f"output_{index:05d}/data_{index:05d}.h5", label)


def check_composite_records(lines, expected, base_cells, signed_fine_mass):
    """Check the cubical patch inventory and shared midpoint current."""
    steps = len(expected)
    fine_cells = (base_cells//2)**3
    leaf_cells = base_cells**3 - (base_cells//4)**3 + fine_cells
    cross_faces = 6*(base_cells//2)**2
    steps_log = [row.split("RAR_FDM_COMPOSITE_STEP_V1", 1)[1].split()
                 for row in lines if "RAR_FDM_COMPOSITE_STEP_V1" in row]
    drifts = [row.split("RAR_FDM_COMPOSITE_DRIFT_V1", 1)[1].split()
              for row in lines if "RAR_FDM_COMPOSITE_DRIFT_V1" in row]
    if [tuple(map(int, row[:3])) for row in steps_log] != [(i, leaf_cells, fine_cells) for i in range(steps)]:
        raise ValueError("Incorrect composite step or leaf inventory")
    if [tuple(map(int, row[:3])) for row in drifts] != [
            (i, d, cross_faces) for i in range(steps) for d in (1, 2)]:
        raise ValueError("Incorrect composite half-drift or interface face inventory")
    step_data = np.asarray([r[3:] for r in steps_log], dtype=float)
    drift_data = np.asarray([r[3:] for r in drifts], dtype=float)
    if not np.isfinite(step_data).all() or not np.isfinite(drift_data).all():
        raise ValueError("Nonfinite composite diagnostic")
    np.testing.assert_allclose(step_data[:, 0], expected, atol=1.e-13, rtol=1.e-10)
    np.testing.assert_allclose(drift_data[:, 0], np.repeat(np.asarray(expected)/2, 2),
                               atol=1.e-13, rtol=1.e-10)
    np.testing.assert_allclose(drift_data[:, 1].sum(), signed_fine_mass, atol=1.e-12, rtol=1.e-6)
    return dict(parent_steps=steps, leaf_cells=leaf_cells, fine_cells=fine_cells, cross_faces=cross_faces,
                   maximum_relative_cn_residual=float(drift_data[:, 4].max()),
                   maximum_interface_balance_error=float(abs(drift_data[:, 3]).max()),
                   maximum_kick_leaf_norm_error=float(step_data[:, 3].max()),
                   maximum_local_affine_residual=float(step_data[:, 4].max()),
                   unsigned_interface_exchange=float(drift_data[:, 2].sum()),
                   signed_interface_exchange=float(drift_data[:, 1].sum()),
                   half_drift_records=drift_data.tolist())

def measure(root, archive, uniform, endpoint):
    expected = json.loads((archive / "controls.json").read_text())["histories"]["wave64"]["parent_intervals"]
    h0, archived_initial, mask, s0 = snap(archive / "wave64", 1, "wave64")
    h1, archived_final, m1, steps = snap(archive / "wave64", 2, "wave64")
    u0, ud0, _, us0 = snap(uniform / "uniform", 1, "uniform")
    u1, ud1, _, us1 = snap(uniform / "uniform", 2, "uniform")
    if (s0, us0, steps, us1) != (0, 0, len(expected), len(expected)):
        raise ValueError("Improper steps in archived comparison")
    np.testing.assert_array_equal(mask, m1)
    np.testing.assert_allclose(list(h0.values()), list(u0.values()), atol=0, rtol=1.e-11)
    np.testing.assert_allclose(list(h1.values()), list(u1.values()), atol=0, rtol=1.e-11)
    end_force = {"uniform": poisson_force(ud1.sum(axis=0), u1)}
    change = {"uniform": end_force["uniform"]-poisson_force(ud0.sum(axis=0), u0)}
    records, mass = {}, {}
    for name in ("native_wave", "composite_wave"):
        run = root / name
        ihead, d0, irefined, start = snap(run, 1, name)
        fhead, d1, frefined, end = snap(run, 2, name)
        if start != 0 or end != steps:
            raise ValueError(f"{name} departed from the common extent")
        np.testing.assert_allclose(fhead["aexp"], endpoint, atol=0, rtol=1.e-11)
        np.testing.assert_allclose(list(ihead.values()), list(h0.values()), atol=0, rtol=1.e-11)
        np.testing.assert_allclose(list(fhead.values()), list(h1.values()), atol=0, rtol=1.e-11)
        np.testing.assert_array_equal(irefined, mask)
        np.testing.assert_array_equal(frefined, mask)
        np.testing.assert_allclose(d0, archived_initial, atol=3.e-12, rtol=0)
        if name == "native_wave":
            np.testing.assert_allclose(d1, archived_final, atol=3.e-12, rtol=0)
        lines = (run / "run.log").read_text().splitlines()
        clocks = audit(lines, 6, steps)
        if not clocks["matched"] or set(clocks["levels"]) != {6, 7}:
            raise ValueError("The gas and wave clocks do not match on the expected levels")
        for entry in clocks["levels"].values():
            if entry["representation"] != "wave" or entry["calls"] != steps:
                raise ValueError("The composite step did not replace the synchronized wave evolution")
        rows = [r.split("RAR_FDM_CLOCK_V1", 1)[1].split() for r in lines if "RAR_FDM_CLOCK_V1" in r]
        np.testing.assert_allclose([float(r[9]) for r in rows if int(r[1]) == 6], expected,
                                   atol=1.e-13, rtol=1.e-10)
        delta_mass = d1.mean(axis=(1, 2, 3))-d0.mean(axis=(1, 2, 3))
        patch = (d1-d0)[:, mask].sum(axis=1)/mask.size
        np.testing.assert_allclose(delta_mass, 0, atol=1.e-10, rtol=0)
        mass[name] = dict(total_change=delta_mass.tolist(), refined_change=patch.tolist())
        if name == "native_wave":
            if any("RAR_FDM_COMPOSITE_" in row for row in lines):
                raise ValueError("The default path unexpectedly used the composite wave step")
        else:
            records = check_composite_records(lines, expected, 64, patch[1])

        end_force[name] = poisson_force(d1.sum(axis=0), fhead)
        change[name] = end_force[name]-poisson_force(d0.sum(axis=0), ihead)
    masks = regions(mask)
    norms = {}
    for lhs, rhs in (("composite_wave", "uniform"), ("native_wave", "uniform"), ("composite_wave", "native_wave")):
        norms[f"{lhs}_minus_{rhs}"] = dict(
            final=compare_regions(end_force[lhs], end_force[rhs], masks, normalization=end_force["uniform"]),
            force_change=compare_regions(change[lhs], change[rhs], masks, normalization=end_force["uniform"]),
            signed_final_component_mean_code={
                n: (end_force[lhs]-end_force[rhs])[:, region].mean(axis=1).tolist() for n,region in masks.items()
            },
        )
    return dict(endpoint=endpoint, diagnostics=records, mass=mass, force=norms)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("archive", type=Path)
    cli.add_argument("uniform", type=Path)
    cli.add_argument("endpoint", type=float)
    args = cli.parse_args()
    print(json.dumps(measure(args.root, args.archive, args.uniform, args.endpoint), indent=2, allow_nan=False))
