"""Verify the seed intervention and compare the distributed HJM force."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from fdm_amr_interface import fields, regions
from fdm_amr_seed_phase_control import parent_clock, snapshot
from fdm_hjm_force_convergence import clocks_and_flux, compare, rank_boundary
from fdm_timestep_convergence import poisson_force
from fdm_uniform_projection import projection


def check(run, phase_mode, steps, level):
    lines = (run/"run.log").read_text().splitlines()
    records = [row.split("RAR_FDM_HJM_SEED_PROLONGATION_V1", 1)[1].split() for row in lines
               if "RAR_FDM_HJM_SEED_PROLONGATION_V1" in row]
    if len(records) != 1 or list(map(int, records[0][:2])) != [phase_mode, (2**level//4)**3]:
        raise ValueError("Incorrect fine-seed region or reconstruction mode")
    mode, octs, remote = map(int, records[0][:3])
    mass, phase, restriction = map(float, records[0][3:])
    if not remote > 0 or not 0 <= mass <= 5e-14 or not 0 < phase < np.pi:
        raise ValueError("Inconsistent distributed seed metadata")
    if phase_mode == 1 and not restriction <= 1e-13:
        raise ValueError("Phase-only seed unexpectedly shifts the initial covered action")
    times = parent_clock(lines, level)
    if len(times) != steps:
        raise ValueError("The matched evolution extent changed")
    return dict(mode=mode, octs=octs, remote_samples=remote, max_oct_density_defect=mass,
                max_seed_phase_offset_rad=phase, max_initial_restricted_phase_shift_rad=restriction,
                evolution=clocks_and_flux(run, level, 2, times))


def seed_fields(path, original, mode, base_level):
    with h5py.File(path, "r") as new, h5py.File(original, "r") as old:
        for level in (base_level, base_level+1):
            for key in ("xg_1", "xg_2", "xg_3", "son_flag", "ngrid_per_cpu"):
                name = f"amr/level_{level}/{key}"
                np.testing.assert_array_equal(new[name][:], old[name][:])
            for key in old[f"hydro/level_{level}"]:
                name = f"hydro/level_{level}/{key}"
                np.testing.assert_array_equal(new[name][:], old[name][:])
        for key in ("psi_re", "psi_im"):
            name = f"gravity/level_{base_level}/{key}"
            np.testing.assert_array_equal(new[name][:], old[name][:])
        psi, native = [np.stack([h[f"gravity/level_{base_level+1}/psi_{component}"][:]
                                for component in ("re", "im")]) for h in (new, old)]
    a, b = [(field[0]+1j*field[1]).reshape(-1, 8) for field in (psi, native)]
    da = abs(a)**2-abs(b)**2
    np.testing.assert_allclose(da.mean(axis=1), 0, rtol=0, atol=3e-15)
    if mode == 1:
        np.testing.assert_allclose(da, 0, atol=3e-15, rtol=0)
    elif np.max(abs(da)) < 1e-8:
        raise ValueError("The intended density variation was not measured")
    def face_stats(field):
        cross = []
        for axis in range(3):
            left = [child for child in range(8) if not (child & (1 << axis))]
            right = np.array(left)+(1 << axis)
            cross.append(field[:, left].conj()*field[:, right])
        product = np.stack(cross)
        return dict(phase_increment_rms_rad=float(np.sqrt(np.mean(np.angle(product)**2))),
                    current_factor_rms=float(np.sqrt(np.mean(product.imag**2))))
    return dict(native=face_stats(b), reconstructed=face_stats(a),
                density_change_rms=float(np.sqrt(np.mean(da**2))),
                max_oct_density_difference=float(np.max(abs(da.mean(axis=1)))))


def measure(baseline, run, uniform, mode, level):
    result = check(run, mode, 13, level)
    clocks = [parent_clock((path/"run.log").read_text().splitlines(), level) for path in (baseline, run)]
    np.testing.assert_allclose(clocks[0], clocks[1], rtol=1e-10, atol=1e-13)
    result["seed"] = seed_fields(snapshot(run, 1), snapshot(baseline, 1), mode, level)
    reference = [projection(uniform, index, 8) for index in (1, 2)]
    regions_for_force = None
    reference_forces = [poisson_force(density.sum(axis=0), header) for header, density, _ in reference]
    r0, r1 = reference_forces
    for name, path in (("baseline", baseline), ("reconstructed", run)):
        pair = [fields(snapshot(path, i), "hjm_case", fine_level=level+1) for i in (1, 2)]
        if regions_for_force is None:
            mask = pair[0][2]
            edge = rank_boundary(snapshot(path, 2), level, 2)
            regions_for_force = regions(mask)
            regions_for_force["fine_interface_at_rank_boundary"] = edge & regions_for_force["fine_interface"]
        for sample, anchor in zip(pair, reference, strict=True):
            np.testing.assert_allclose(list(sample[0].values()), list(anchor[0].values()), rtol=1e-11, atol=0)
            np.testing.assert_equal(sample[3], anchor[2])
            np.testing.assert_array_equal(sample[2], mask)
        np.testing.assert_array_equal(edge, rank_boundary(snapshot(path, 2), level, 2))
        g0, g1 = [poisson_force(frame[1].sum(axis=0), frame[0]) for frame in pair]
        drift = (pair[1][1]-pair[0][1]).mean(axis=(1, 2, 3))
        np.testing.assert_allclose(drift, 0, rtol=0, atol=1e-10)
        result[name] = dict(initial=compare(g0, r0, regions_for_force, r1),
                            final=compare(g1, r1, regions_for_force, r1),
                            change=compare(g1-g0, r1-r0, regions_for_force, r1),
                            mass_change=drift.tolist())
        if name == "baseline":
            initial_original = g0
        if name == "reconstructed" and mode == 1:
            np.testing.assert_allclose(g0, initial_original, atol=3e-16, rtol=0)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=("gate", "measure"))
    cli.add_argument("mode", type=int, choices=(1, 2))
    cli.add_argument("baseline", type=Path)
    cli.add_argument("run", type=Path)
    cli.add_argument("uniform", type=Path)
    cli.add_argument("--base-level", type=int, default=7, choices=(6, 7))
    args = cli.parse_args()
    result = check(args.run, args.mode, 1, args.base_level) if args.stage == "gate" else measure(
        args.baseline, args.run, args.uniform, args.mode, args.base_level)
    print(json.dumps(result, indent=2, allow_nan=False))
