"""Matched HJM–wave force and rank-decomposition comparison."""

import argparse
import json
from pathlib import Path
import struct

import h5py
import numpy as np
from scipy.ndimage import distance_transform_edt

from check_fdm_clock import audit
from check_fdm_interface_flux import audit_flux, audit_subcycles
from fdm_amr_interface import compare_regions, fields, regions
from fdm_amr_seed_phase_control import parent_clock, snapshot
from fdm_timestep_convergence import poisson_force
from fdm_uniform_projection import projection
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates
from rar_zoom_source import CHILD


CASES = (("base64_rank1", 6, 1), ("base64_rank2", 6, 2), ("base128_rank2", 7, 2))


def setup_mask(run, level):
    """Register [.25,.5)^3 on each native base grid."""
    for folder, size, active in (("ic", 2**level, True), ("ic_fine", 2**(level+1), False)):
        path = run / folder
        with (path / "ic_deltab").open("rb") as stream:
            header = stream.read(56)
        if len(header) != 56 or struct.unpack_from("<4i", header) != (48, size, size, size):
            raise ValueError("Unexpected GRAFIC header for the fixed-patch mask")
        width = struct.pack("<i", size**2*4)
        plane = np.zeros((size, size), dtype="<f4")
        blank = width+plane.tobytes()+width
        plane[size//4:size//2, size//4:size//2] = 1
        filled = width+plane.tobytes()+width
        with (path / "ic_refmap").open("xb") as stream:
            stream.write(header)
            for z in range(size):
                stream.write(filled if active and size//4 <= z < size//2 else blank)


def rank_boundary(path, level, ranks):
    """Locate base-grid ownership boundaries on the common analysis mesh."""
    with h5py.File(path, "r") as handle:
        group = handle[f"amr/level_{level}"]
        counts = group["ngrid_per_cpu"][:].ravel()
        centre = np.column_stack([group[f"xg_{i}"][:] for i in (1, 2, 3)])
    if len(counts) != ranks or counts.sum() != len(centre) or min(counts) <= 0:
        raise ValueError("Wrong MPI domain inventory")
    parent = grid_parent_coordinates(centre, level)
    coords = tuple((2*parent[:, None]+CHILD).reshape(-1, 3).T)
    owners = np.full((2**level,)*3, -1, dtype=int)
    owners[coords] = np.repeat(np.arange(ranks), 8*counts)
    if np.any(owners < 0) or np.unique(parent, axis=0).shape[0] != len(parent):
        raise ValueError("Rank ownership is incomplete or overlapping")
    factor = 2**(7-level)
    fine = owners.repeat(factor, 0).repeat(factor, 1).repeat(factor, 2)
    edge = np.logical_or.reduce([fine != np.roll(fine, i, axis=axis)
                                 for axis in range(3) for i in (-1, 1)])
    return distance_transform_edt(~edge) <= 4 if ranks > 1 else None


def clocks_and_flux(path, level, ranks, times):
    lines = (path / "run.log").read_text().splitlines()
    steps = len(times)
    data = audit(lines, level, steps)
    if (not data["matched"] or set(data["levels"]) != {level, level+1}
            or data["levels"][level]["representation"] != "hjm"
            or data["levels"][level+1]["representation"] != "wave"):
        raise ValueError("HJM, wave and gas must share the accepted intervals")
    np.testing.assert_allclose(parent_clock(lines, level), times, rtol=1e-10, atol=1e-13)
    records = [row.split("RAR_FDM_CLOCK_V1", 1)[1].split() for row in lines
               if "RAR_FDM_CLOCK_V1" in row]
    flux = audit_flux(lines, steps, level+1, half_drifts_per_step=4)
    subcycles = audit_subcycles(lines, records, steps, level, flux)
    means, fine = {}, set()
    for row in lines:
        if "RAR_FDM_POISSON_BACKGROUND_V1" in row:
            step, lev, cycle, value = row.split("RAR_FDM_POISSON_BACKGROUND_V1", 1)[1].split()
            step, lev, cycle, value = int(step), int(lev), int(cycle), float(value)
            if lev == level and cycle == 1:
                means[step] = value
            elif lev == level+1 and cycle in (1, 2):
                fine.add((step, cycle))
            else:
                raise ValueError("Unexpected Poisson solves")
            if not 0.999999 < value < 1.000001 or value != means.get(step):
                raise ValueError("Inconsistent base and fine Poisson background")
    if any((step, cycle) not in fine for step in range(steps) for cycle in (1, 2)):
        raise ValueError("Missing refined Poisson subcycle")
    credits = [row.split("RAR_FDM_REMOTE_CREDIT_V1", 1)[1].split() for row in lines
               if "RAR_FDM_REMOTE_CREDIT_V1" in row]
    if ranks == 2 and (len(credits) != len(flux) or min(int(row[2]) for row in credits) <= 0
                       or min(float(row[3]) for row in credits) <= 0):
        raise ValueError("The MPI run missed remote coarse-fine flux")
    return dict(clocks=data, subcycles=subcycles, poisson_means=means,
                peak_half_drift_mass_closure=max(abs(row["closure_over_unsigned"]) for row in flux),
                remote_faces=[int(row[2]) for row in credits])


def compare(candidate, reference, masks, normalization):
    result = compare_regions(candidate, reference, masks, normalization=normalization)
    diff = candidate-reference
    for name, mask in masks.items():
        error = np.sqrt(np.sum(diff[:, mask]**2, axis=0))
        values = result[name]
        values["p95_over_reference_rms"] = float(np.quantile(error, .95)/values["reference_rms_code"])
        values["signed_mean_code"] = diff[:, mask].mean(axis=1).tolist()
    return result


def measure(base_run, uniform, fine_run=None):
    ref = [projection(uniform, i, 8) for i in (1, 2)]
    lines = (uniform / "run.log").read_text().splitlines()
    dt = parent_clock(lines, 8)
    if len(dt) != 13 or [step for _, _, step in ref] != [0, 13]:
        raise ValueError("Incorrect uniform control timeline")
    forces = [poisson_force(density.sum(axis=0), header) for header, density, _ in ref]
    result, histories = {}, {}
    shared_mask = None
    for index, (name, level, ranks) in enumerate(CASES):
        run = base_run.parent / f"{base_run.name}_{index}"
        if name == "base128_rank2" and fine_run is not None:
            run = fine_run
        pair = [fields(snapshot(run, i), "hjm_case", fine_level=level+1) for i in (1, 2)]
        mask = pair[0][2]
        if shared_mask is None:
            shared_mask = mask
        for state, control in zip(pair, ref, strict=True):
            header, _, refined, step = state
            np.testing.assert_array_equal(refined, shared_mask)
            np.testing.assert_allclose(list(header.values()), list(control[0].values()), atol=0, rtol=1e-11)
            if step != control[2]:
                raise ValueError(f"{name}: snapshot at a different step")
        edges = rank_boundary(snapshot(run, 2), level, ranks)
        region = regions(mask)
        if ranks > 1:
            region["rank_boundary"] = edges
            region["fine_interface_at_rank_boundary"] = edges & region["fine_interface"]
        mass = pair[1][1].mean(axis=(1, 2, 3))-pair[0][1].mean(axis=(1, 2, 3))
        np.testing.assert_allclose(mass, 0, rtol=0, atol=1e-10)
        v0, v1 = (poisson_force(density.sum(axis=0), header) for header, density, _, _ in pair)
        histories[name] = (v0, v1, region)
        result[name] = dict(
            initial=compare(v0, forces[0], region, forces[1]), final=compare(v1, forces[1], region, forces[1]),
            change=compare(v1-v0, forces[1]-forces[0], region, forces[1]),
            mass_change=mass.tolist(), diagnostics=clocks_and_flux(run, level, ranks, dt))
    v0, v1, rank_masks = histories["base64_rank2"]
    u0, u1, _ = histories["base64_rank1"]
    return dict(cases=result, rank_control=dict(
        initial=compare(v0, u0, rank_masks, forces[1]), final=compare(v1, u1, rank_masks, forces[1]),
        change=compare(v1-v0, u1-u0, rank_masks, forces[1])))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="mode", required=True)
    prepare = commands.add_parser("mask")
    prepare.add_argument("run", type=Path)
    prepare.add_argument("level", type=int, choices=(6, 7))
    analyze = commands.add_parser("measure")
    analyze.add_argument("base_run", type=Path)
    analyze.add_argument("uniform", type=Path)
    analyze.add_argument("--fine-run", type=Path)
    args = cli.parse_args()
    if args.mode == "mask":
        setup_mask(args.run, args.level)
    else:
        print(json.dumps(measure(args.base_run, args.uniform, args.fine_run), indent=2, allow_nan=False))
