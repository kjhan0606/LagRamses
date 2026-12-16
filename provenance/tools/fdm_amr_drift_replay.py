"""Replay the composite and uniform wave operators on archived initial states."""

import argparse
import json
from pathlib import Path
import re

import h5py
import numpy as np

from analyze_qumond_spherical_reference import periodic_poisson, read_uniform_gravity_fields
from fdm_amr_composite_native import snap
from fdm_amr_interface import compare_regions, regions
from fdm_amr_seed_phase import FIELDS, load_patch
from fdm_amr_seed_phase_control import parent_clock, snapshot
from fdm_composite_kinetic import create_mesh, evolve, incidence
from fdm_timestep_convergence import poisson_force
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates
from rar_zoom_source import CHILD

AXES = (0, 1, 2)


def coarse_wave(path, level):
    with h5py.File(path, "r") as handle:
        amr = handle[f"amr/level_{level}"]
        centres = np.column_stack([amr[f"xg_{i}"][:] for i in (1, 2, 3)])
        parent = grid_parent_coordinates(centres, level)
        coords = (2*parent[:, None]+CHILD).reshape(-1, 3)
        n = 2**level
        if len(coords) != n**3 or len(np.unique(parent, axis=0)) != n**3//8:
            raise ValueError("Base wave needs complete, nonoverlapping octs")
        group = handle[f"gravity/level_{level}"]
        wave = np.empty((n,)*3, dtype=complex)
        wave[tuple(coords.T)] = group["psi_re"][:] + 1j*group["psi_im"][:]
    return wave


def to_coarse_centres(field):
    """Take band-limited values at parent centres, half a fine cell away."""
    n = len(field)
    spectrum = np.fft.fftn(field)
    # The periodic interpolation is well resolved for the registered modes.
    for axis in AXES:
        tail = np.take(spectrum, n//2, axis=axis)
        if np.linalg.norm(tail) > 1e-9*np.linalg.norm(spectrum):
            raise ValueError("The Nyquist plane prevents a unique resolved half-cell shift")
    phase = np.exp(1j*np.pi*np.fft.fftfreq(n))
    shift = phase[:, None, None]*phase[None, :, None]*phase[None, None, :]
    result = np.fft.ifftn(spectrum*shift)[::2, ::2, ::2].copy()
    return result.real if np.isrealobj(field) else result


def assemble(mesh, coarse, fine):
    return np.r_[coarse[mesh.coarse_ids >= 0], fine[mesh.fine[mesh.owner]]]


def read_timing(run, level):
    lines = (run/"run.log").read_text()
    match = re.findall(r"hbar_code\s*=\s*(\S+)", lines)
    if len(match) != 1 or not 0 < float(match[0]) < 1:
        raise ValueError("Missing effective wave kinetic coefficient")
    return float(match[0]), parent_clock(lines.splitlines(), level), lines.splitlines()


def replay(repeated, interpolated, uniform):
    ref_path = snapshot(uniform, 1)
    old_path, new_path = [snapshot(run, 1) for run in (repeated, interpolated)]
    raw = [load_patch(path, ref_path) for path in (old_path, new_path)]
    level, indices, _ = raw[0]
    np.testing.assert_equal(raw[1][0], level)
    np.testing.assert_array_equal(raw[1][1], indices)
    n = 2**level
    mesh = create_mesh(n//2)
    fine_mask = mesh.fine[mesh.owner]
    target = np.min(np.column_stack(np.nonzero(fine_mask)), axis=0)
    offset = target-np.min(np.asarray(indices), axis=1)
    if np.any(offset % 2 != 0):
        raise ValueError("The inferred shift changes the coarse-cell grid")
    def align(field):
        return np.roll(field, offset if len(field) == n else offset//2, axis=AXES)

    found = np.zeros((n,)*3, dtype=bool)
    found[indices] = True
    np.testing.assert_array_equal(align(found), fine_mask)
    (re, im), _, _, _ = read_uniform_gravity_fields(ref_path, FIELDS)
    wave = align(re + 1j*im)
    variants = {"uniform_sampled": assemble(mesh, to_coarse_centres(wave), wave)}
    for name, path, (_, _, fine_values) in zip(("repeated", "interpolated"),
                                               (old_path, new_path), raw, strict=True):
        native_fine = np.zeros(wave.shape, dtype=complex)
        native_fine[indices] = fine_values
        variants[name] = assemble(mesh, align(coarse_wave(path, level-1)), align(native_fine))

    hbar, clock, lines = read_timing(repeated, level-1)
    for run, lev in ((interpolated, level-1), (uniform, level)):
        h, other_clock, _ = read_timing(run, lev)
        np.testing.assert_equal(h, hbar)
        np.testing.assert_allclose(other_clock, clock, atol=1e-13, rtol=1e-10)
    intervals = clock[:, 2]
    if len(intervals) != 13 or min(intervals) <= 0:
        raise ValueError("Unexpected archived time sequence")
    jump, weight, cross = incidence(mesh, True)
    weight *= hbar
    inv_root = 1/np.sqrt(mesh.volume)
    op = (0.5*(jump.T@jump.multiply(weight[:, None]))).multiply(inv_root[:, None]).multiply(inv_root[None, :]).tocsr()
    # Calibrate the Python matrix against the native first kinetic half-step.
    expected = next(line.split("RAR_FDM_COMPOSITE_DRIFT_V1")[1].split() for line in lines
                    if "RAR_FDM_COMPOSITE_DRIFT_V1" in line)
    first_dt = intervals[0]/2
    np.testing.assert_allclose(float(expected[3]), first_dt, rtol=1e-12)
    _, native_flux = evolve(op, jump, weight, cross, mesh, variants["repeated"], first_dt, 1)
    for key, target_flux in zip(("signed_patch_gain", "unsigned_interface_exchange"), expected[4:6], strict=True):
        # hbar is rounded to four significant figures in the archived log.
        np.testing.assert_allclose(native_flux[key], float(target_flux), rtol=4e-4, atol=2e-15)

    h0, density0, _, _ = snap(uniform, 1, "uniform")
    h1, density1, _, _ = snap(uniform, 2, "uniform")
    live_end = poisson_force(align(density1.sum(axis=0)), h1)
    fixed_phi = periodic_poisson(align(density0.sum(axis=0)), 1/n)
    fixed_phi *= 1.5*h0["aexp"]*h0["omega_m"]/(4*np.pi)
    coarse_phi = to_coarse_centres(fixed_phi)
    leaf_phi = assemble(mesh, coarse_phi, fixed_phi)
    discrete = 2*np.cos(2*np.pi*np.fft.fftfreq(n))-2
    energy = -0.5*hbar*n*n*(discrete[:, None, None]+discrete[None, :, None]+discrete[None, None, :])
    masks = regions(fine_mask)

    def uniform_drift(psi, dt):
        return np.fft.ifftn(np.exp(-1j*dt*energy)*np.fft.fftn(psi))

    def composite_drift(psi, dt):
        return evolve(op, jump, weight, cross, mesh, psi, dt, 1)[0]

    scenarios = {}
    for name, kick in (("free", False), ("shared_frozen_potential", True)):
        u = wave.copy()
        v = {key: values.copy() for key, values in variants.items()}
        for step, dt in enumerate(intervals):
            for drift in (1, 2):
                u = uniform_drift(u, dt/2)
                v = {key: composite_drift(state, dt/2) for key, state in v.items()}
                if kick and drift == 1:
                    u *= np.exp(-1j*dt*fixed_phi/hbar)
                    k = np.exp(-1j*dt*leaf_phi/hbar)
                    for values in v.values():
                        values *= k
                if step == 0 and drift == 1 and not kick:
                    uniform_change = poisson_force(abs(u)**2-abs(wave)**2, h1)
                    first = {
                        key: compare_regions(poisson_force((abs(state)**2-abs(variants[key])**2)[mesh.owner], h1),
                                             uniform_change, masks, normalization=live_end)
                        for key, state in v.items()}
        uniform_change = poisson_force(abs(u)**2-abs(wave)**2, h1)
        scenarios[name] = {
            key: compare_regions(poisson_force((abs(state)**2-abs(variants[key])**2)[mesh.owner], h1),
                                 uniform_change, masks, normalization=live_end)
            for key, state in v.items()}
    return dict(hbar_code=hbar, aligned_offset=offset.tolist(), intervals=intervals.tolist(),
                first_native_flux_expected=[float(value) for value in expected[4:6]],
                first_native_flux_replayed=native_flux,
                frozen_kick_phase_max_per_step_rad=float(np.max(abs(fixed_phi))*max(intervals)/hbar),
                first_drift=first, endpoint=scenarios)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repeated", "interpolated", "uniform"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(json.dumps(replay(args.repeated, args.interpolated, args.uniform), indent=2, allow_nan=False))
