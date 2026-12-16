"""Compare same-epoch AMR gas and FDM fields across a fixed interface."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.ndimage import distance_transform_edt

from fdm_timestep_convergence import poisson_force
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates
from rar_zoom_source import fdm_layout, leaf_grid
from check_fdm_clock import audit


LEVEL = 7
N = 2**LEVEL
CASES = ("all_wave", "hjm_wave", "uniform")


def fields(path, case):
    with h5py.File(path, "r") as snapshot:
        attrs = snapshot["header"].attrs
        header = {key: float(attrs[key].item()) for key in ("aexp", "time", "omega_m", "omega_b", "boxlen")}
        step = int(attrs["nstep_coarse"].item())
        first, last, boundary = (int(attrs[key].item()) for key in ("levelmin", "nlevelmax", "nboundary"))
        if (first, last, boundary, header["boxlen"]) != (7 if case == "uniform" else 6, 7, 0, 1.0):
            raise ValueError(f"{case} does not use the registered periodic 64–128 mesh")
        wave = fdm_layout(path, snapshot)
        if wave["first_wave_level"] != (7 if case.startswith("hjm_") else 0) or "particles" in snapshot:
            raise ValueError(f"{case} does not use the registered pure FDM representation")
        grid = np.stack([leaf_grid(snapshot, np.zeros(3, dtype=int), LEVEL, N, wave=layout) * N**3
                         for layout in (None, wave)])
        if not np.isfinite(grid).all() or np.min(grid[0]) <= 0 or np.min(grid[1]) < 0:
            raise ValueError(f"{case} has invalid densities")

        refined = None
        if case != "uniform":
            finest = snapshot["amr/level_7"]
            coordinates = np.column_stack([finest[f"xg_{axis}"][:] for axis in (1, 2, 3)])
            coarse_cells = grid_parent_coordinates(coordinates, LEVEL)
            selected = np.zeros((N//2,)*3, dtype=bool)
            selected[tuple(coarse_cells.T)] = True
            if selected.sum() != len(coordinates) or not 0 < selected.mean() < 1:
                raise ValueError(f"{case} does not contain a distinct partial refined mask")
            if any(np.take(selected, (0, -1), axis=axis).any() for axis in range(3)):
                raise ValueError(f"{case} patch touches the periodic seam")
            refined = selected.repeat(2, 0).repeat(2, 1).repeat(2, 2)
    return header, grid, refined, step


def regions(refined):
    inside = distance_transform_edt(refined)
    outside = distance_transform_edt(~refined)
    masks = {"fine_interior": inside > 4, "fine_interface": refined & (inside <= 4),
             "coarse_interface": ~refined & (outside <= 4), "coarse_exterior": outside > 4}
    if any(not mask.any() for mask in masks.values()):
        raise ValueError("An interface or interior region is empty")
    np.testing.assert_array_equal(sum(masks.values()), np.ones_like(refined))
    return masks


def lowpass_force(fields, max_mode):
    """Keep spherical integer modes on the common periodic box."""
    n = fields.shape[-1]
    mode = np.fft.fftfreq(n, d=1/n)
    last = np.fft.rfftfreq(n, d=1/n)
    select = mode[:, None, None]**2 + mode[None, :, None]**2 + last[None, None, :]**2 <= max_mode**2
    axes = (-3, -2, -1)
    return np.fft.irfftn(np.fft.rfftn(fields, axes=axes) * select, s=(n,)*3, axes=axes)


def compare_regions(other, reference, masks):
    delta = other - reference
    summaries = {}
    for name, mask in masks.items():
        rms = float(np.sqrt(np.mean(np.sum(delta[:, mask]**2, axis=0))))
        ref = float(np.sqrt(np.mean(np.sum(reference[:, mask]**2, axis=0))))
        summaries[name] = dict(delta_rms_code=rms, reference_rms_code=ref,
                               delta_over_reference=rms/ref if ref > 0 else None)
    return summaries


def compare(root, endpoint, *, spectral_bands=False, subcycle=False):
    cases = (*CASES, 'hjm_subcycle') if subcycle else CASES
    raw = {case: [fields(root / case / f"output_{i:05d}/data_{i:05d}.h5", case)
                  for i in (1, 2)] for case in cases}
    initial_a = float(np.float32(.01))
    refined = raw["all_wave"][0][2]
    masks = regions(refined)
    report = dict(endpoint=endpoint, report_level=LEVEL, regions={key: int(mask.sum()) for key, mask in masks.items()},
                  histories={}, force_change_comparison={})
    force_change = {}
    force_initial = {}
    for case, (initial, final) in raw.items():
        for index, (header, _, mask, step) in enumerate((initial, final)):
            reference = raw["uniform"][index][0]
            np.testing.assert_allclose(list(header.values()), list(reference.values()), rtol=1e-10, atol=0)
            np.testing.assert_allclose(header["aexp"], (initial_a, endpoint)[index], rtol=1e-11, atol=0)
            if case != "uniform":
                np.testing.assert_array_equal(mask, refined)
            if index == 0 and step != 0:
                raise ValueError(f"{case} initial state had already evolved")
        header, density, _, steps = final
        first = LEVEL if case == "uniform" else LEVEL-1
        clocks = audit((root / case / "run.log").read_text().splitlines(), first, steps)
        if not clocks["matched"] or set(clocks["levels"]) != set(range(first, LEVEL+1)):
            raise ValueError(f"{case} has unmatched time integration")
        if clocks["levels"][first]["representation"] != ("hjm" if case.startswith("hjm_") else "wave"):
            raise ValueError(f"{case} did not exercise its expected FDM representation")
        calls = clocks["levels"][LEVEL]["calls"]
        if calls != steps * (2 if case == "hjm_subcycle" else 1):
            raise ValueError(f"{case} has incorrect fine-step count")
        source_mass = np.array([initial[1].mean(axis=(1, 2, 3)), density.mean(axis=(1, 2, 3))])
        fraction = header["omega_b"] / header["omega_m"]
        np.testing.assert_allclose(source_mass[0], [fraction, 1-fraction], rtol=1e-7, atol=0)
        report["histories"][case] = dict(
            steps=steps, mass_initial=source_mass[0].tolist(), mass_final=source_mass[1].tolist(),
            mass_drift_fraction=(source_mass[1]/source_mass[0]-1).tolist(),
            mass_change_in_refined_region=(np.sum((density-initial[1])[:, refined], axis=1)/N**3).tolist(),
        )
        # Both models use the same periodic Poisson operator at each saved epoch.
        # Subtract the initial force separately to remove a static deposition offset.
        force_initial[case] = poisson_force(initial[1].sum(axis=0), initial[0])
        force_change[case] = poisson_force(density.sum(axis=0), header) - force_initial[case]

    pairs = (("hjm_wave", "all_wave"), ("all_wave", "uniform"), ("hjm_wave", "uniform"))
    if subcycle:
        pairs += (("hjm_subcycle", "hjm_wave"), ("hjm_subcycle", "uniform"))
    for other, reference in pairs:
        report["force_change_comparison"][f"{other}_versus_{reference}"] = compare_regions(
            force_change[other], force_change[reference], masks)
    if spectral_bands:
        report["spectral_bands"] = {}
        for limit in (8, 16):
            initial = {case: lowpass_force(force_initial[case], limit) for case in cases}
            change = {case: lowpass_force(force_change[case], limit) for case in cases}
            report["spectral_bands"][limit] = {
                f"{other}_versus_{ref}": {
                    "initial_force": compare_regions(initial[other], initial[ref], masks),
                    "force_change": compare_regions(change[other], change[ref], masks),
                } for other, ref in pairs
            }
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("endpoint", type=float)
    parser.add_argument("--spectral-bands", action="store_true")
    parser.add_argument("--subcycle", action="store_true")
    args = parser.parse_args()
    print(json.dumps(compare(args.root, args.endpoint, spectral_bands=args.spectral_bands, subcycle=args.subcycle),
                     indent=2, allow_nan=False))
