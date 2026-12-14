"""Compare the first cosmological gravity solve with the two initial density fields."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from check_fdm_grafic_phase import read_uniform_gravity_fields
from analyze_qumond_spherical_reference import periodic_poisson, fourth_order_force


def signed_projection(force, info, a):
    """Return signed sine and cosine coefficients in k² potential units per curvature."""
    scale = info["curvature_amplitude"]
    if force.shape != (3, 32, 32, 32) or not np.isfinite(scale) or scale <= 0:
        raise ValueError("Invalid signed mesh or normalization")
    np.testing.assert_allclose(a, 1/(1+info["z"]), rtol=6e-8, atol=0)
    spectrum = np.fft.fftn(force, axes=(1, 2, 3)) * (2/32**3)
    rows = []
    if info["vectors"] != [[1,0,0], [0,0,8], [2,-3,6]]:
        raise ValueError("Unexpected signed wavevectors")
    for mode, offset, forecast in zip(info["vectors"], info["offsets_rad"], info["gravity_forecast"], strict=True):
        if forecast["vector"] != mode:
            raise ValueError("Wrong forecast order")
        length = np.linalg.norm(mode)
        unit = np.asarray(mode)/length
        # Unit-box force is -grad(phi_code), phi_code = a² phi / (L H0/c)².
        conversion = (2*np.pi*length)*(67/299792.458)**2/(a*a*scale)
        measured = 1j * np.exp(-1j*offset) * spectrum[(slice(None), *mode)] * conversion
        prediction = forecast["interpolated_sync"] * np.asarray(forecast["response_xyz"])
        norm = np.linalg.norm(prediction)
        if not np.isfinite(norm) or norm <= 0:
            raise ValueError("Unresolved signed gravity forecast")
        error = np.linalg.norm(measured - prediction)/norm
        if not np.isfinite(error) or error > 3.e-5:
            raise ValueError(f"Signed gravity mismatch at {mode}: {error}")
        longitudinal = unit @ measured.real
        rows.append(dict(vector=mode, relative_error=float(error), sine_xyz=measured.real.tolist(),
                         cosine_xyz=measured.imag.tolist(), transverse_xyz=(measured.real-longitudinal*unit).tolist(),
                         measured_minus_psi=float(longitudinal-forecast["k2_psi"]),
                         measured_minus_forecast=float(longitudinal-unit@prediction)))
    return rows


def check_force(run, start=0, *, signed=False):
    first, second = [run / f"output_{i:05d}/data_{i:05d}.h5" for i in (start+1, start+2)]
    epochs = []
    for step, path in enumerate((first, second), start):
        with h5py.File(path, "r") as handle:
            attrs = handle["header"].attrs
            if np.asarray(attrs["nstep_coarse"]).item() != step:
                raise ValueError("Expected consecutive coarse steps")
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
    # The stored force was computed before the wave and gas advanced.
    potentials = [periodic_poisson(rho, dx) * (1.5 * om * a / (4 * np.pi))
                  for rho in densities]
    forces = np.stack([fourth_order_force(phi, dx) for phi in potentials])
    design = forces.reshape(2, -1).T
    report = dict(initial_a=a, next_a=a1)
    if signed:
        if start != 0:
            raise ValueError("Signed forecast applies only to the first force")
        # Physical transfer modes can be nearly proportional. Check their sum without fitting two weights.
        report["signed_modes"] = signed_projection(saved[1:], json.loads((run/"signed_modes.json").read_text()), a)
    else:
        if np.linalg.cond(design) > 10:
            raise ValueError("The two forces cannot be separated reliably")
        weights = np.linalg.lstsq(design, saved[1:].ravel(), rcond=None)[0]
        report.update(gas_force_coefficient=float(weights[0]), wave_force_coefficient=float(weights[1]))
    for name, measured, expected in (
        ("potential", saved[0] - saved[0].mean(), sum(potentials)),
        ("force", saved[1:], forces.sum(axis=0)),
    ):
        report[name + "_relative_l2"] = float(np.linalg.norm(measured - expected)
                                              / np.linalg.norm(expected))
    if (not np.isfinite([report["force_relative_l2"], report["potential_relative_l2"]]).all()
            or (not signed and (not np.isfinite(weights).all() or max(abs(weights - 1)) > 1e-7))
            or max(report["force_relative_l2"], report["potential_relative_l2"]) > 1e-7):
        raise ValueError(f"Stored gravity solve disagrees with pre-drift mass: {report}")
    if start:
        # Replace only one source with its preceding density. Keep the
        # current scale factor and the other source fixed in each test.
        prior = run / f"output_{start:05d}/data_{start:05d}.h5"
        prev_wave, _, prev_box, prev_n = read_uniform_gravity_fields(prior, ("psi_re", "psi_im"))
        prev_gas, _, _, _ = read_uniform_gravity_fields(prior, ("uold_1",), group="hydro")
        if prev_box != box or prev_n != n:
            raise ValueError("Previous source mesh differs")
        norm = np.linalg.norm(forces.sum(axis=0))
        for i, stale in enumerate((prev_gas[0],np.sum(prev_wave**2,axis=0))):
            name = ("gas","wave")[i]
            delta = periodic_poisson(stale-densities[i],dx) * (1.5 * om * a / (4*np.pi))
            change = fourth_order_force(delta,dx)
            gap = float(np.linalg.norm(change)/norm)
            stale_error = float(np.linalg.norm(saved[1:]-forces.sum(axis=0)-change)/norm)
            if not np.isfinite([gap,stale_error]).all():
                raise ValueError("Nonfinite previous source comparison")
            report[name+"_update"] = dict(force_shift_relative_l2=gap,
                                          stale_error_relative_l2=stale_error,
                                          resolved=gap>2.e-7 and stale_error>1.e-7)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--signed", action="store_true")
    args = parser.parse_args()
    print(json.dumps(check_force(args.run, signed=args.signed), indent=2, allow_nan=False))
