"""Integrate longitudinal tracer motion on the two linear BIMOND metrics."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chart_particles import particles, vertex_fields
from test_shared_tracks import bind


def integrate(lib, run, wave, initial, analytic, steps):
    """Initialize from the first time only. Reserve the analytic endpoint for comparison."""
    mode, advance = bind(lib)
    a, b = run["start"], run["end"]
    background = (run["mass_per_sector_mpc_minus2"], run["vacuum"], run["box_mpc"], run["mesh"])
    if wave.shape != (len(initial), 3) or initial.shape != analytic.shape or analytic.shape != (len(wave), 4):
        raise ValueError("Inconsistent phase and transfer tables")
    states = initial.copy(order="C")
    tracks = np.empty((len(wave), 2, 3))
    reference = np.empty_like(tracks)
    for k, vector in enumerate(wave):
        for method, lo, hi, n, y, q in (
                (mode, a, a, 1, states[k], tracks[k]),
                (advance, a, b, steps, states[k], tracks[k]),
                (mode, b, b, 1, analytic[k].copy(), reference[k])):
            status = method(lo, hi, *background, vector, n, y, q)
            if status:
                raise ValueError(f"Mode {k} failed with status {status} in {method.__name__}")
    return tracks, reference, states


def relative_error(actual, target, axis):
    if actual.shape != target.shape or not np.isfinite([actual, target]).all():
        raise ValueError("Invalid comparison fields")
    scale = np.sqrt(np.sum(target**2, axis=axis))
    if not np.all(np.isfinite(scale) & (scale > 0)):
        raise ValueError("Undefined relative scale")
    return np.sqrt(np.sum((actual-target)**2, axis=axis))/scale


def check_native(path, position, velocity):
    count = position.shape[1]
    with h5py.File(path, "r") as f:
        h = f["header"].attrs
        if h["nstep_coarse"].item() != 0 or h["aexp"].item() != 1. or h["boxlen"].item() != 1.:
            raise ValueError("Expected the initial unit-box test dump")
        p = f["particles"]
        ids = p["identity"][:]
        order = np.argsort(ids)
        np.testing.assert_array_equal(ids[order], np.arange(1, 2*count+1))
        np.testing.assert_array_equal(p["ptypep"][:][order], np.repeat([1, 30], count))
        def load(letter):
            return np.column_stack([p[f"{letter}_{j}"][:][order] for j in (1, 2, 3)]).reshape(2,count,3)
        origin = np.indices((32,)*3)[::-1].reshape(3,-1).T/32.
        def offset(x):
            return (x-origin+.5) % 1. - .5
        return np.stack([relative_error(offset(position), offset(load("x")), (1,2)),
                         relative_error(velocity, load("v"), (1,2))], axis=1)


def run_check(phase, reader):
    from test_chart_fft import bind as mesh_library
    settings = json.loads((phase/"comparison.json").read_text())
    metadata = json.loads((reader/"input.json").read_text())
    n = settings["mesh"]
    if (settings["cosmological_normalization"] is not False or settings["vacuum"] != 0
            or n != 32 or not metadata["linear_test_only"]
            or metadata["transfer_scale_factor"] != settings["end"]
            or settings["start"] != .01 or settings["end"] != .011699877790578905):
        raise ValueError("Unexpected BIMOND G451 linear response")
    with np.load(phase/"common.npz", allow_pickle=False) as c, np.load(phase/"relative.npz", allow_pickle=False) as r:
        for key in ("xyz", "phase", "shells"):
            np.testing.assert_array_equal(c[key], r[key])
        wave = np.ascontiguousarray(c["xyz"], np.int32)
        angles = np.ascontiguousarray(c["phase"], np.float64)
        initial = c["initial"]+r["initial"]
        analytic = c["analytic"]+r["analytic"]
        reader_state = np.ascontiguousarray(c["final"]+r["final"])
    if len(wave) != 1054 or angles.shape != (1054,):
        raise ValueError("Unexpected phase roster")
    project, propagate, _, _ = mesh_library()
    results = []
    for steps in (65536, 131072):
        q, target, states = integrate(Path("chart.so").resolve(), settings, wave, initial, analytic, steps)
        error = relative_error(q, target, 0)
        state_error = relative_error(states, analytic, 0)
        results.append(dict(steps=steps, sector_errors=error.tolist(), state_errors=state_error.tolist()))
    if (max(error.max(), state_error.max()) >= 1.e-6 or
            np.max(error) >= .1*np.max(results[0]["sector_errors"])):
        raise ArithmeticError(f"Insufficient temporal convergence {results}")
    mesh = np.empty((n,n,n,2,10))
    if project(n, len(wave), wave, angles, q, mesh):
        raise ArithmeticError("Native chart synthesis failed")
    x, v, _ = particles(vertex_fields(mesh), metadata["amplitude"])
    dump = reader/"output_00001/data_00001.h5"
    native = check_native(dump, x, v)
    # The reader used the earlier scalar production tables, with fewer steps.
    # Separate that integration error from the I/O and trajectory errors.
    end = settings["end"]
    if propagate(end, end, settings["mass_per_sector_mpc_minus2"], 0., settings["box_mpc"],
                 n, len(wave), wave, angles, 1, reader_state, mesh):
        raise ArithmeticError("Reader endpoint reconstruction failed")
    stored_x, stored_v, _ = particles(vertex_fields(mesh), metadata["amplitude"])
    io = check_native(dump, stored_x, stored_v)
    if np.max(io) >= 1.e-6:
        raise ArithmeticError(f"Incorrect particle ordering or input amplitude {io}")
    if project(n, len(wave), wave, angles, target, mesh):
        raise ArithmeticError("Analytic endpoint reconstruction failed")
    exact_x, exact_v, _ = particles(vertex_fields(mesh), metadata["amplitude"])
    reference = check_native(dump, exact_x, exact_v)
    origin = np.indices((n,)*3)[::-1].reshape(3,-1).T/n
    displacement = (exact_x-origin+.5)%1.-.5
    path_error = np.stack([relative_error(displacement+((x-exact_x+.5)%1.-.5), displacement, (1,2)),
                           relative_error(v, exact_v, (1,2))], axis=1)
    if np.max(path_error) >= 1.e-6 or np.any(native > reference + (1.+reference)*1.e-6):
        raise ArithmeticError(f"Particle trajectories disagree {path_error}, {native}, {reference}")
    return dict(start=settings["start"], end=settings["end"], modes=len(wave),
                particles_per_sector=n**3, test_amplitude=metadata["amplitude"],
                sectors=["ordinary", "twin"], sector_columns=["displacement", "drift", "acceleration"],
                state_columns=["Psi", "U", "D", "W"], comparisons=results,
                particle_columns=["displacement", "drift"],
                trajectory_vs_analytic=path_error.tolist(), reader_projection_vs_dump=io.tolist(),
                trajectory_vs_dump=native.tolist(), analytic_vs_dump=reference.tolist(),
                scope="Linear tracer evolution at fixed labels in a common dust background. "
                      "The HDF5 comparison uses the step-zero input dump and a numerical amplitude.")


if __name__ == "__main__":
    print(json.dumps(run_check(*map(Path,sys.argv[1:])), indent=2, allow_nan=False))
