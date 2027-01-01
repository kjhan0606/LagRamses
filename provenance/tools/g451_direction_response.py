"""Compare the evolved G451 response to one imposed QUMOND field with its initial prediction."""

import argparse
import json
import os
from pathlib import Path

import h5py
import numpy as np
from scipy.fft import set_workers

import g451_translation as selection
from g451_curvature import A0, constants, minus_divergence, tests
from peak_uniform_force import forces
from rar_zoom_source import leaf_grid


def gas_mass(snapshot, expected, external):
    with h5py.File(snapshot, "r") as data:
        header = data["header"].attrs
        np.testing.assert_allclose(header["aexp"].item(), expected["aexp"], rtol=1.e-13)
        np.testing.assert_allclose(np.ravel(header["qumond_accelerations"]), [100 * A0, *external],
                                   rtol=1.e-13, atol=0.)
        fields = ("nstep_coarse", "qumond_force_enabled", "qumond_source_generation", "qumond_source_mode")
        if tuple(header[key].item() for key in fields) != (160, 1, 160, 127):
            raise ValueError(f"Unexpected QUMOND checkpoint identity in {snapshot}")
        if any(expected[k] for k in ("particles", "active_stars", "cumulative_births", "sinks")):
            raise ValueError("The gas-only comparison requires empty star and particle inventories")
        gas = leaf_grid(data, np.zeros(3, dtype=int), 8, selection.N)
        np.testing.assert_allclose(gas.sum(), expected["gas_mass_code"], rtol=1.e-11)
        gas *= selection.N**3 * header["omega_m"].item() / header["omega_b"].item()
    np.testing.assert_allclose((gas / gas.mean()).std(), expected["base_grid_std_delta"], rtol=1.e-10)
    return gas


def compare(actual, predicted, mask):
    measured, reference = actual[mask], predicted[mask]
    residual = reference - measured
    return dict(actual=selection.summary(actual, mask), predicted=selection.summary(predicted, mask),
                actual_std=measured.std(), predicted_std=reference.std(),
                correlation=np.corrcoef(measured, reference)[0, 1],
                same_sign_fraction=np.mean(measured * reference > 0.),
                raw_rms_ratio=np.linalg.norm(residual) / np.linalg.norm(measured),
                centered_rms_ratio=residual.std() / measured.std())


def response(seed, zero, imposed):
    archived = selection.read("curvature.json")
    control = selection.read("controls.json")["q"]
    applied = selection.read("measurement.json")
    ext = np.array(applied["field_cm_s2"])
    direction = archived["full"]["orientation"]
    np.testing.assert_allclose(ext / (100 * A0), np.array(direction["e1"]) * direction["applied_in_a0"],
                               rtol=1.e-13, atol=0.)
    if applied["label"] != "p1" or (control["force_calls"], applied["force_calls"]) != (321, 321):
        raise ValueError("Expected the full positive first-axis evolution")
    c = constants(zero)
    for key, value in constants(imposed).items():
        np.testing.assert_allclose(value, c[key], rtol=1.e-11, atol=0.)

    history = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
    cells = np.column_stack([history["i" + axis] for axis in "xyz"]).astype(int)
    window = selection.Footprint(cells, selection.SHAPE)
    if len(cells) != 2015:
        raise ValueError("G451 progenitor footprint is incomplete")
    extent = selection.padded_extent(seed, "q")
    forbidden = np.zeros(selection.SHAPE, dtype=bool)
    forbidden[tuple(slice(lo, hi) for lo, hi in extent.T)] = True
    valid = window.outside(forbidden)
    start_checks = {}
    initial, density, flow = selection.initial(seed, "q", window, history, valid, start_checks)

    gas_zero = gas_mass(zero, control, [0., 0., 0.])
    np.testing.assert_allclose(gas_zero[tuple(cells.T)], history["q_epoch"], rtol=1.e-11, atol=0.)
    gas_ext = gas_mass(imposed, applied, ext)
    for gas, case in ((gas_zero, control), (gas_ext, applied)):
        np.testing.assert_allclose(gas[tuple(cells.T)].mean() / initial[selection.ZERO] - 1.,
                                   case["f"], atol=2.e-14, rtol=0.)
    actual = window.means(gas_ext - gas_zero) / initial
    del gas_ext, gas_zero

    raw, offset = selection.grid(seed / "q/ics/level_008/ic_deltab", 99, 8, omega_m=selection.OM["q"])
    if offset.any():
        raise ValueError("Expected the full periodic initial gas grid")
    delta = raw.T.astype(float)
    rhs = (delta - delta.mean()) * c["rhs_factor"]
    newton, plain, en, eq = forces(rhs, 1.)
    check, forced, ext_en, ext_eq = forces(rhs, 1., external=ext / (100 * A0))
    np.testing.assert_array_equal(newton, check)
    del newton, check, rhs
    predicted = window.means(minus_divergence(1. + delta, forced - plain)) * c["factor"] / initial
    del forced, plain, delta
    target = dict(actual=actual[selection.ZERO], predicted=predicted[selection.ZERO])
    np.testing.assert_allclose(target["actual"], applied["f"] - control["f"], atol=2.e-14, rtol=0.)
    np.testing.assert_allclose(target["predicted"], archived["full"]["plus_e1"] - archived["full"]["base"],
                               rtol=1.e-10, atol=0.)
    return dict(z_initial=99, z_final=applied["z"], interval_myr=c["elapsed_myr"],
                external_cm_s2=ext.tolist(), target=target, initial=start_checks,
                poisson_residuals=[en, eq, ext_en, ext_eq],
                all_outside=compare(actual, predicted, valid),
                matched={str(width): compare(actual, predicted,
                                              valid & selection.close(density, width)
                                              & selection.close(flow, width))
                         for width in selection.WIDTHS})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("seed", "zero", "imposed"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    with set_workers(int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))):
        tests()
        result = response(args.seed, args.zero, args.imposed)
    Path("response.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
