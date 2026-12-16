"""Compare FDM states and reconstructed Poisson forces at one scale factor."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from analyze_qumond_spherical_reference import (
    fourth_order_force,
    periodic_poisson,
    read_uniform_gravity_fields,
)
from check_fdm_clock import audit

FRAMES = ("synchronous", "count")
RATES = ("base", "0.025", "0.0125")
REFINED_RATES = ("0.00625", "0.003125")


def snapshot(path):
    with h5py.File(path) as data:
        hdr = data["header"].attrs
        header = {key: float(hdr[key].item()) for key in ("aexp", "time", "omega_m")}
        header["steps"] = int(hdr["nstep_coarse"].item())
    gas, _, box, n = read_uniform_gravity_fields(path, ("uold_1",), group="hydro")
    psi, _, wb, wn = read_uniform_gravity_fields(path, ("psi_re", "psi_im"))
    if (box, wb, n, wn) != (1., 1., 32, 32):
        raise ValueError("Expected a common periodic 32 cubed mesh")
    wave = psi[0] + 1j * psi[1]
    return header, gas[0], wave


def poisson_force(density, header):
    dx = 1. / len(density)
    coefficient = 1.5 * header["aexp"] * header["omega_m"] / (4 * np.pi)
    return fourth_order_force(periodic_poisson(density, dx), dx) * coefficient


def compare(left, right):
    """Normalize force differences to the right-hand state's total force."""
    header, gas, psi = left
    ref, gas_ref, psi_ref = right
    np.testing.assert_allclose([header[key] for key in ("aexp", "time", "omega_m")],
                               [ref[key] for key in ("aexp", "time", "omega_m")],
                               rtol=1.e-11, atol=0)
    wave, wave_ref = abs(psi)**2, abs(psi_ref)**2
    def norm(field):
        return float(np.linalg.norm(field))

    def density_error(field, reference):
        return norm(field - reference) / norm(reference - reference.mean())

    gas_force = poisson_force(gas - gas_ref, ref)
    wave_force = poisson_force(wave - wave_ref, ref)
    denominator = norm(poisson_force(gas_ref + wave_ref, ref))
    alignment = np.angle(np.vdot(psi, psi_ref))
    return dict(gas_contrast_error=density_error(gas, gas_ref),
                wave_contrast_error=density_error(wave, wave_ref),
                wave_phase_aligned_error=norm(psi * np.exp(1j * alignment) - psi_ref) / norm(psi_ref),
                gas_force_error=norm(gas_force) / denominator,
                wave_force_error=norm(wave_force) / denominator,
                total_force_error=norm(gas_force + wave_force) / denominator)


def difference_force(count, synchronous):
    _, gas_count, psi_count = count
    header, gas_sync, psi_sync = synchronous
    density_difference = (gas_count - gas_sync) + (abs(psi_count)**2 - abs(psi_sync)**2)
    return poisson_force(density_difference, header)


def main(root, synchronous, count, *, refined=False):
    rates = RATES + REFINED_RATES if refined else RATES
    pairs = tuple(zip(rates[:-1], rates[1:], strict=True))
    states, clocks, drift = {}, {}, {}
    for frame, parent in zip(FRAMES, (synchronous, count), strict=True):
        initial = snapshot(parent / "output_00001/data_00001.h5")
        for rate in rates:
            run = parent if rate == "base" else root / f"{frame}_{rate}"
            final_id = "00003" if rate == "base" else "00002"
            state = snapshot(run / f"output_{final_id}/data_{final_id}.h5")
            if rate != "base":
                repeat = snapshot(run / "output_00001/data_00001.h5")
                for measured, original in zip(repeat[1:], initial[1:], strict=True):
                    np.testing.assert_array_equal(measured, original)
            lines = (run / "run.log").read_text().splitlines()
            steps = state[0]["steps"]
            clock = audit(lines, 5, steps)
            rows = [line.split("RAR_FDM_CLOCK_V1", 1)[1].split()
                    for line in lines if "RAR_FDM_CLOCK_V1" in line]
            if not clock["matched"] or clock["levels"][5]["representation"] != "wave":
                raise ValueError("Gas and wave clocks do not agree")
            np.testing.assert_allclose([float(rows[0][5]), float(rows[-1][6])],
                                       [initial[0]["time"], state[0]["time"]], rtol=1.e-13)
            states[frame, rate] = state
            clocks[frame, rate] = (steps, max(float(row[7]) for row in rows))
            drift[frame, rate] = [
                float((after.sum() - before.sum()) / before.sum())
                for before, after in ((initial[1], state[1]), (abs(initial[2])**2, abs(state[2])**2))
            ]
            np.testing.assert_allclose(drift[frame, rate], [0., 0.], rtol=0., atol=1.e-10)
        ladder = [clocks[frame, rate] for rate in rates]
        if not all(n2 > n1 and h2 < h1 for (n1, h1), (n2, h2) in zip(ladder[:-1], ladder[1:])):
            raise ValueError("The timestep refinement ladder did not refine")

    temporal = {
        frame: {f"{left}_vs_{right}": compare(states[frame, left], states[frame, right])
                for left, right in pairs}
        for frame in FRAMES
    }
    density_frame = {rate: compare(states["count", rate], states["synchronous", rate]) for rate in rates}
    vector_shifts = {rate: difference_force(states["count", rate], states["synchronous", rate])
                     for rate in rates}
    paired_change = {}
    for coarse, fine in pairs:
        header, gas, psi = states["synchronous", fine]
        difference = np.linalg.norm(vector_shifts[fine] - vector_shifts[coarse])
        full_norm = np.linalg.norm(poisson_force(gas + abs(psi)**2, header))
        signal = np.linalg.norm(vector_shifts[fine])
        paired_change[f"{coarse}_vs_{fine}"] = dict(
            relative_to_synchronous_force=float(difference / full_norm),
            relative_to_fine_density_convention_difference=float(difference / signal) if signal else None,
        )
    result = dict(endpoint=states["synchronous", "base"][0]["aexp"],
                  clocks={frame: {rate: dict(steps=clocks[frame, rate][0],
                                             max_supercomoving_step=clocks[frame, rate][1],
                                             gas_and_wave_fractional_mass_change=drift[frame, rate])
                                  for rate in rates} for frame in FRAMES},
                  temporal=temporal, coordinate_count_minus_synchronous=density_frame,
                  paired_force_vector_change=paired_change)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "synchronous", "count"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--refined", action="store_true")
    args = parser.parse_args()
    main(args.root, args.synchronous, args.count, refined=args.refined)
