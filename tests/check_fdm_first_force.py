"""Compare the first cosmological gravity solve with the two initial density fields."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from check_fdm_grafic_phase import read_uniform_gravity_fields
from analyze_qumond_spherical_reference import periodic_poisson, fourth_order_force


def check_force(run):
    first, second = [run / f"output_{i:05d}/data_{i:05d}.h5" for i in (1, 2)]
    epochs = []
    for step, path in enumerate((first, second)):
        with h5py.File(path, "r") as handle:
            attrs = handle["header"].attrs
            if np.asarray(attrs["nstep_coarse"]).item() != step:
                raise ValueError("Expected coarse steps zero and one")
            epochs.append(tuple(float(np.asarray(attrs[k]).item())
                                for k in ("aexp", "time", "omega_m", "omega_b")))
    (a, t, om, ob), (a1, t1, om1, ob1) = epochs
    if not (np.isfinite(epochs).all() and 0 < a < a1 and t < t1
            and 0 < ob < om and (om, ob) == (om1, ob1)):
        raise ValueError("Inconsistent cosmological sequence")
    wave, _, box, n = read_uniform_gravity_fields(first, ("psi_re", "psi_im"))
    gas, _, _, _ = read_uniform_gravity_fields(first, ("uold_1",), group="hydro")
    saved, _, box1, n1 = read_uniform_gravity_fields(second, ("phi", "f_1", "f_2", "f_3"))
    if box != 1 or box1 != box or n1 != n:
        raise ValueError("Expected identical periodic unit meshes")
    dx = box / n
    densities = (gas[0], np.sum(wave**2, axis=0))
    # The force stored at step one was computed before the wave and gas advanced.
    potentials = [periodic_poisson(rho, dx) * (1.5 * om * a / (4 * np.pi))
                  for rho in densities]
    forces = np.stack([fourth_order_force(phi, dx) for phi in potentials])
    design = forces.reshape(2, -1).T
    if np.linalg.cond(design) > 10:
        raise ValueError("The two forces cannot be separated reliably")
    weights = np.linalg.lstsq(design, saved[1:].ravel(), rcond=None)[0]
    report = dict(initial_a=a, next_a=a1, gas_force_coefficient=float(weights[0]),
                  wave_force_coefficient=float(weights[1]))
    for name, measured, expected in (
        ("potential", saved[0] - saved[0].mean(), sum(potentials)),
        ("force", saved[1:], forces.sum(axis=0)),
    ):
        report[name + "_relative_l2"] = float(np.linalg.norm(measured - expected)
                                              / np.linalg.norm(expected))
    if (not np.isfinite(list(report.values())).all() or max(abs(weights - 1)) > 1e-7
            or max(report["force_relative_l2"], report["potential_relative_l2"]) > 1e-7):
        raise ValueError(f"First gravity solve disagrees with initial mass: {report}")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    print(json.dumps(check_force(parser.parse_args().run), indent=2, allow_nan=False))
