"""Serialize phase-matched BIMOND chart fields and check the native reader."""

import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chart_particles import particles, vertex_fields
from test_chart_fft import bind
from verify_bimond_two_sector import deposit

ORDINARY = 1
TWIN = 30
MASS_PER_SECTOR = 1.e-3
TEST_COUNT_MAX = 1.e-4


def make_records(grid):
    """Use the unit-box positions and velocities in chart time for an I/O test."""
    n = grid.shape[0]
    count = grid[..., 0]
    maximum = float(np.max(abs(count)))
    if not np.isfinite(maximum) or maximum <= 0.:
        raise ValueError("Expected nonzero two-sector count fields")
    amplitude = TEST_COUNT_MAX / maximum
    position, velocity, _ = particles(vertex_fields(grid), amplitude)
    records = np.empty((2, n**3, 8))
    records[..., :3] = position - .5
    records[..., 3:6] = velocity
    records[..., 6] = MASS_PER_SECTOR / n**3
    records[..., 7] = np.array([ORDINARY, TWIN])[:, None]
    residual = []
    for sector in range(2):
        # deposit returns axes in XYZ order; the chart stores ZYX.
        measured = deposit(position[sector], records[sector, :, 6], n).T / MASS_PER_SECTOR - 1.
        linear = amplitude * count[..., sector]
        error = float(np.max(abs(measured - linear)) / TEST_COUNT_MAX)
        if not np.isfinite(error) or error > 10 * TEST_COUNT_MAX:
            raise ValueError(f"Finite particle density disagrees with the linear chart in sector {sector}: {error:g}")
        residual.append(error)
    return records.reshape(-1, 8), dict(amplitude=amplitude, count_max=TEST_COUNT_MAX,
                                        finite_cic_error_over_peak_count=residual, particles_per_sector=n**3)


def prepare(source, destination):
    run = json.loads((source / "comparison.json").read_text())
    if run["cosmological_normalization"] is not False or run["vacuum"] != 0:
        raise ValueError("Expected the shared dust transfer validation data")
    with np.load(source / "common.npz", allow_pickle=False) as common, \
            np.load(source / "relative.npz", allow_pickle=False) as relative:
        for key in ("xyz", "phase", "shells"):
            np.testing.assert_array_equal(common[key], relative[key])
        wave = np.ascontiguousarray(common["xyz"], dtype=np.int32)
        phase = np.ascontiguousarray(common["phase"], dtype=np.float64)
        state = np.ascontiguousarray(common["final"] + relative["final"], dtype=np.float64)
    n = run["mesh"]
    if n != 32 or len(wave) != 1054 or state.shape != (len(wave), 4):
        raise ValueError("Unexpected G451 mesh or wave roster")
    _, project_state, _, _ = bind()
    grid = np.empty((n, n, n, 2, 10))
    end = run["end"]
    status = project_state(end, end, run["mass_per_sector_mpc_minus2"], 0., run["box_mpc"],
                           n, len(wave), wave, phase, 1, state, grid)
    if status:
        raise ValueError(f"Endpoint projection returned status {status}")
    records, report = make_records(grid)
    np.savetxt(destination / "ic_part", records, fmt=["%.17e"] * 7 + ["%d"])
    report.update(transfer_scale_factor=end, input_modes=len(wave), input_n=run["input_n"],
                  linear_test_only=True, sector_mass_code=MASS_PER_SECTOR)
    (destination / "input.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


def compare_particles(records, native):
    header = native["header"].attrs
    if (header["nstep_coarse"].item() != 0 or header["aexp"].item() != 1.
            or header["boxlen"].item() != 1. or header["levelmin"].item() != 5
            or header["nlevelmax"].item() != 5 or header["ncpu"].item() != 1):
        raise ValueError("The saved state must be the unit-box input before any evolution")
    part = native["particles"]
    order = np.argsort(part["identity"][:])
    np.testing.assert_array_equal(part["identity"][:][order], np.arange(1, len(records) + 1))
    np.testing.assert_array_equal(part["ptypep"][:][order], records[:, 7])
    fields = ["x_1", "x_2", "x_3", "v_1", "v_2", "v_3", "mass"]
    saved = np.column_stack([part[key][:][order] for key in fields])
    if not np.isfinite(saved).all():
        raise ValueError("Nonfinite values in the native particle state")
    np.testing.assert_allclose(saved[:, :3], records[:, :3] + .5, rtol=0., atol=2.e-15)
    np.testing.assert_allclose(saved[:, 3:], records[:, 3:7], rtol=2.e-15, atol=0.)
    return dict(step=0, ordinary=int(np.count_nonzero(records[:, 7] == ORDINARY)),
                twin=int(np.count_nonzero(records[:, 7] == TWIN)),
                max_position_error=float(np.max(abs(saved[:, :3] - (records[:, :3] + .5)))),
                max_velocity_error=float(np.max(abs(saved[:, 3:6] - records[:, 3:6]))))


def assess(directory):
    records = np.loadtxt(directory / "ic_part")
    if records.shape != (2 * 32**3, 8):
        raise ValueError("Unexpected eight-column ASCII particle roster")
    with h5py.File(directory / "output_00001/data_00001.h5", "r") as native:
        return compare_particles(records, native)


if __name__ == "__main__":
    action, *paths = sys.argv[1:]
    if action == "prepare":
        prepare(*map(Path, paths))
    elif action == "assess" and len(paths) == 1:
        print(json.dumps(assess(Path(paths[0])), indent=2, allow_nan=False))
    else:
        raise SystemExit("Use prepare PHASE_ARTIFACTS RUN or assess RUN")
