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


def fields(path, case, *, fine_level=LEVEL):
    with h5py.File(path, "r") as snapshot:
        attrs = snapshot["header"].attrs
        header = {key: float(attrs[key].item()) for key in ("aexp", "time", "omega_m", "omega_b", "boxlen")}
        step = int(attrs["nstep_coarse"].item())
        first, last, boundary = (int(attrs[key].item()) for key in ("levelmin", "nlevelmax", "nboundary"))
        if (first, last, boundary, header["boxlen"]) != (fine_level if case == "uniform" else fine_level-1, fine_level, 0, 1.0):
            raise ValueError(f"{case} does not use the registered periodic mesh")
        wave = fdm_layout(path, snapshot)
        if wave["first_wave_level"] != (fine_level if case.startswith("hjm_") else 0) or "particles" in snapshot:
            raise ValueError(f"{case} does not use the registered pure FDM representation")
        grid = np.stack([leaf_grid(snapshot, np.zeros(3, dtype=int), LEVEL, N, wave=layout) * N**3
                         for layout in (None, wave)])
        if not np.isfinite(grid).all() or np.min(grid[0]) <= 0 or np.min(grid[1]) < 0:
            raise ValueError(f"{case} has invalid densities")

        refined = None
        if case != "uniform":
            finest = snapshot[f"amr/level_{fine_level}"]
            coordinates = np.column_stack([finest[f"xg_{axis}"][:] for axis in (1, 2, 3)])
            coarse_cells = grid_parent_coordinates(coordinates, fine_level)
            selected = np.zeros((2**(fine_level-1),)*3, dtype=bool)
            selected[tuple(coarse_cells.T)] = True
            if selected.sum() != len(coordinates) or not 0 < selected.mean() < 1:
                raise ValueError(f"{case} does not contain a distinct partial refined mask")
            if any(np.take(selected, (0, -1), axis=axis).any() for axis in range(3)):
                raise ValueError(f"{case} patch touches the periodic seam")
            repeat = 2**(LEVEL-fine_level+1)
            refined = selected.repeat(repeat, 0).repeat(repeat, 1).repeat(repeat, 2)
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


def compare_regions(other, reference, masks, *, normalization=None):
    delta = other - reference
    norm_field = reference if normalization is None else normalization
    summaries = {}
    for name, mask in masks.items():
        rms = float(np.sqrt(np.mean(np.sum(delta[:, mask]**2, axis=0))))
        ref = float(np.sqrt(np.mean(np.sum(norm_field[:, mask]**2, axis=0))))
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


def compare_temporal(root, endpoint):
    """Measure force differences between actual accepted timestep ladders."""
    names = ("base_step", "half_step", "quarter_step")
    base = root / names[0]
    initial_header, initial_density, refined, initial_step = fields(
        base / "output_00001/data_00001.h5", "hjm_subcycle")
    if initial_step != 0:
        raise ValueError("The baseline initial state already evolved")
    masks = regions(refined)
    initial_mass = initial_density.mean(axis=(1, 2, 3))
    patch_mass = initial_density[:, refined].sum(axis=1) / N**3
    initial_force = poisson_force(initial_density.sum(axis=0), initial_header)
    histories = {}
    force = {}
    final_header = None
    for name, number in zip(names, (2, 1, 1), strict=True):
        run = root / name
        header, density, mask, steps = fields(
            run / f"output_{number:05d}/data_{number:05d}.h5", "hjm_subcycle")
        np.testing.assert_allclose(header["aexp"], endpoint, rtol=1.e-11, atol=0)
        if final_header is None:
            final_header = header
        np.testing.assert_allclose(list(header.values()), list(final_header.values()), rtol=1.e-11, atol=0)
        np.testing.assert_array_equal(mask, refined)
        lines = (run / "run.log").read_text().splitlines()
        clocks = audit(lines, LEVEL-1, steps)
        levels = clocks["levels"]
        if (not clocks["matched"] or set(levels) != {LEVEL-1, LEVEL}
                or levels[LEVEL-1]["representation"] != "hjm"
                or levels[LEVEL]["representation"] != "wave" or levels[LEVEL]["calls"] != 2*steps):
            raise ValueError(f"{name} did not retain the subcycled HJM–wave clock")
        rows = [line.split("RAR_FDM_CLOCK_V1", 1)[1].split()
                for line in lines if "RAR_FDM_CLOCK_V1" in line]
        np.testing.assert_allclose([float(rows[0][5]), float(rows[-1][6])],
                                   [initial_header["time"], header["time"]], rtol=1.e-13, atol=0)
        mass_drift = density.mean(axis=(1, 2, 3)) / initial_mass - 1
        np.testing.assert_allclose(mass_drift, 0, rtol=0, atol=1.e-10)
        histories[name] = dict(parent_steps=steps, wave_steps=2*steps,
                               parent_dt_max=max(float(row[9]) for row in rows if int(row[1]) == LEVEL-1),
                               wave_dt_max=max(float(row[9]) for row in rows if int(row[1]) == LEVEL),
                               mass_drift_fraction=mass_drift.tolist(),
                               refined_mass_change=(density[:, refined].sum(axis=1)/N**3-patch_mass).tolist())
        force[name] = poisson_force(density.sum(axis=0), header)
    for left, right in zip(names[:-1], names[1:], strict=True):
        fine, coarse = histories[right], histories[left]
        if (fine["parent_steps"] <= coarse["parent_steps"]
                or fine["parent_dt_max"] >= coarse["parent_dt_max"]
                or fine["wave_dt_max"] >= coarse["wave_dt_max"]):
            raise ValueError("The accepted time intervals did not refine")

    comparisons = {}
    for label, limit in (("full", None), ("modes_le_8", 8), ("modes_le_16", 16)):
        vectors = [force[name] for name in names]
        original = initial_force
        if limit is not None:
            vectors = [lowpass_force(vector, limit) for vector in vectors]
            original = lowpass_force(original, limit)
        coarse, medium, fine = vectors
        fine_change = fine - original
        difference_first = compare_regions(coarse, medium, masks, normalization=fine_change)
        difference_second = compare_regions(medium, fine, masks, normalization=fine_change)
        comparisons[label] = dict(base_minus_half=difference_first, half_minus_quarter=difference_second,
                                  half_vs_quarter_final=compare_regions(medium, fine, masks))
    return dict(endpoint=endpoint, report_level=LEVEL, histories=histories, comparisons=comparisons)


def attribute_force_difference(gas, fdm, masks):
    """Decompose the mean squared vector error including the interference term."""
    attribution = {}
    for name, mask in masks.items():
        g, f = gas[:, mask], fdm[:, mask]
        g2 = float(np.mean(np.sum(g*g, axis=0)))
        f2 = float(np.mean(np.sum(f*f, axis=0)))
        cross = float(2*np.mean(np.sum(g*f, axis=0)))
        total = float(np.mean(np.sum((g+f)**2, axis=0)))
        np.testing.assert_allclose(g2+f2+cross, total, rtol=1.e-12, atol=1.e-36)
        attribution[name] = dict(
            total_rms_code=float(np.sqrt(total)),
            gas_rms_code=float(np.sqrt(g2)),
            fdm_rms_code=float(np.sqrt(f2)),
            gas_fraction_of_squared_difference=g2/total if total > 0 else None,
            fdm_fraction_of_squared_difference=f2/total if total > 0 else None,
            cross_fraction_of_squared_difference=cross/total if total > 0 else None,
        )
    return attribution


def compare_spatial(root, endpoint, *, sources=False):
    """Compare a fixed physical patch on a common conservative deposition mesh."""
    cases = (("mesh32", 6), ("mesh64", 7), ("mesh128", 8))
    reference_epochs = None
    refined = None
    changes, histories = {}, {}
    source_changes, final_forces = {}, {}
    for name, fine_level in cases:
        run = root / name
        initial_run = root / "mesh64_initial" if name == "mesh64" else run
        initial_id, final_id = (1, 1) if name == "mesh64" else (1, 2)
        initial, density0, mask0, start = fields(
            initial_run / f"output_{initial_id:05d}/data_{initial_id:05d}.h5",
            "hjm_subcycle", fine_level=fine_level)
        final, density1, mask1, steps = fields(
            run / f"output_{final_id:05d}/data_{final_id:05d}.h5",
            "hjm_subcycle", fine_level=fine_level)
        np.testing.assert_allclose([initial["aexp"], final["aexp"]],
                                   [float(np.float32(.01)), endpoint], rtol=1.e-11, atol=0)
        if start != 0:
            raise ValueError(f"{name} initial density already evolved")
        epochs = list(initial.values()) + list(final.values())
        if reference_epochs is None:
            reference_epochs, refined = epochs, mask0
        np.testing.assert_allclose(epochs, reference_epochs, rtol=1.e-11, atol=0)
        np.testing.assert_array_equal(mask0, refined)
        np.testing.assert_array_equal(mask1, refined)
        lines = (run / "run.log").read_text().splitlines()
        clock = audit(lines, fine_level-1, steps)
        levels = clock["levels"]
        if (not clock["matched"] or set(levels) != {fine_level-1, fine_level}
                or levels[fine_level-1]["representation"] != "hjm"
                or levels[fine_level]["representation"] != "wave"
                or levels[fine_level]["calls"] != 2*steps):
            raise ValueError(f"{name} did not retain the subcycled HJM–wave clock")
        mass_drift = density1.mean(axis=(1, 2, 3))/density0.mean(axis=(1, 2, 3)) - 1
        np.testing.assert_allclose(mass_drift, 0, atol=1.e-10, rtol=0)
        rows = [line.split("RAR_FDM_CLOCK_V1", 1)[1].split()
                for line in lines if "RAR_FDM_CLOCK_V1" in line]
        intervals = [float(row[9]) for row in rows if int(row[1]) == fine_level-1]
        histories[name] = dict(parent_steps=steps, parent_dt_max=max(intervals),
                               parent_intervals=intervals, mass_drift_fraction=mass_drift.tolist(),
                               refined_mass_change=(np.sum((density1-density0)[:, refined], axis=1)/N**3).tolist())
        final_force = poisson_force(density1.sum(axis=0), final)
        changes[name] = final_force - poisson_force(density0.sum(axis=0), initial)
        if sources:
            final_forces[name] = final_force
            source_changes[name] = np.stack([
                poisson_force(after, final) - poisson_force(before, initial)
                for after, before in zip(density1, density0, strict=True)
            ])
            closure = np.linalg.norm(source_changes[name].sum(axis=0) - changes[name])
            if closure > 1.e-10*np.linalg.norm(changes[name]):
                raise ValueError(f"{name} source forces do not reproduce the total change")
    # Separate any time-step differences from the nominal fixed-cap design.
    common_steps = len({len(h["parent_intervals"]) for h in histories.values()}) == 1
    if common_steps:
        common_steps = all(np.allclose(h["parent_intervals"], histories["mesh64"]["parent_intervals"],
                                       atol=1.e-13, rtol=1.e-10) for h in histories.values())
    masks = regions(refined)
    comparisons = {}
    for label, limit in (("full", None), ("modes_le_8", 8), ("modes_le_16", 16)):
        vectors = [changes[name] for name, _ in cases]
        if limit is not None:
            vectors = [lowpass_force(vector, limit) for vector in vectors]
        coarse, middle, fine = vectors
        comparisons[label] = dict(mesh32_minus_mesh64=compare_regions(coarse, middle, masks, normalization=fine),
                                  mesh64_minus_mesh128=compare_regions(middle, fine, masks))
        if sources:
            source = [source_changes[name] for name, _ in cases]
            final = [final_forces[name] for name, _ in cases]
            if limit is not None:
                source = [np.stack([lowpass_force(part, limit) for part in field]) for field in source]
                final = [lowpass_force(field, limit) for field in final]
            comparisons[label]["sources"] = {}
            for i, pair in enumerate(("mesh32_minus_mesh64", "mesh64_minus_mesh128")):
                gas, fdm = source[i] - source[i+1]
                parts = attribute_force_difference(gas, fdm, masks)
                for region, row in parts.items():
                    rms = comparisons[label][pair][region]["delta_rms_code"]
                    np.testing.assert_allclose(row["total_rms_code"], rms, rtol=1.e-9, atol=1.e-30)
                comparisons[label]["sources"][pair] = dict(
                    components=parts,
                    force_change_relative_to_finest_final=compare_regions(
                        vectors[i], vectors[i+1], masks, normalization=final[-1]),
                    final_force_relative_to_finest_final=compare_regions(
                        final[i], final[i+1], masks, normalization=final[-1]),
                )
    return dict(endpoint=endpoint, report_level=LEVEL, common_parent_steps=bool(common_steps),
                histories=histories, comparisons=comparisons)


def compare_wave_controls(root, endpoint, *, quantum_pressure=False):
    """Compare spatial and solver effects with matched parent clocks."""
    cases = {
        "wave64": (7, 1, "wave64", 2),
        "wave128": (8, 1, "wave128", 2),
        "hjm_sync64": (7, 1, "hjm_sync64", 2),
        "hjm_sub64": (7, 2, "hjm_initial64", 1),
        "hjm_sub128": (8, 2, "hjm_sub128", 2),
    }
    if quantum_pressure:
        cases["hjm_qp64"] = (7, 1, "hjm_qp64", 2)
    reference_epochs = None
    histories, final_forces, changes = {}, {}, {}
    hjm_initial_density = None
    for name, (fine_level, children, initial_run, final_id) in cases.items():
        run = root / name
        initial, d0, m0, start = fields(
            root / initial_run / "output_00001/data_00001.h5", name, fine_level=fine_level)
        final, d1, m1, steps = fields(
            run / f"output_{final_id:05d}/data_{final_id:05d}.h5", name, fine_level=fine_level)
        if quantum_pressure and name == "hjm_sync64":
            hjm_initial_density = d0
        if name == "hjm_qp64":
            np.testing.assert_array_equal(d0, hjm_initial_density)
        np.testing.assert_allclose([initial["aexp"], final["aexp"]],
                                   [float(np.float32(.01)), endpoint], rtol=1.e-11, atol=0)
        if start != 0:
            raise ValueError(f"{name} initial state has evolved")
        epochs = list(initial.values()) + list(final.values())
        if reference_epochs is None:
            reference_epochs, refined = epochs, m0
        np.testing.assert_allclose(epochs, reference_epochs, rtol=1.e-11, atol=0)
        np.testing.assert_array_equal(m0, refined)
        np.testing.assert_array_equal(m1, refined)
        lines = (run / "run.log").read_text().splitlines()
        clocks = audit(lines, fine_level-1, steps)
        levels = clocks["levels"]
        expected = "hjm" if name.startswith("hjm_") else "wave"
        if (not clocks["matched"] or set(levels) != {fine_level-1, fine_level}
                or levels[fine_level-1]["representation"] != expected
                or levels[fine_level]["representation"] != "wave"
                or levels[fine_level]["calls"] != children*steps):
            raise ValueError(f"{name} did not retain the expected integration path")
        rows = [line.split("RAR_FDM_CLOCK_V1", 1)[1].split()
                for line in lines if "RAR_FDM_CLOCK_V1" in line]
        np.testing.assert_allclose([float(rows[0][5]), float(rows[-1][6])],
                                   [initial["time"], final["time"]], rtol=1.e-13, atol=0)
        dt = [float(row[9]) for row in rows if int(row[1]) == fine_level-1]
        drift = d1.mean(axis=(1, 2, 3)) / d0.mean(axis=(1, 2, 3)) - 1
        np.testing.assert_allclose(drift, 0, rtol=0, atol=1.e-10)
        histories[name] = dict(parent_intervals=dt, parent_steps=steps, wave_steps=children*steps,
                               mass_drift_fraction=drift.tolist())
        final_forces[name] = poisson_force(d1.sum(axis=0), final)
        changes[name] = final_forces[name] - poisson_force(d0.sum(axis=0), initial)
    for h in histories.values():
        np.testing.assert_allclose(h["parent_intervals"], histories["wave64"]["parent_intervals"],
                                   rtol=1.e-10, atol=1.e-13)

    masks = regions(refined)
    pairs = {
        "wave_spatial": ("wave64", "wave128"),
        "hybrid_spatial": ("hjm_sub64", "hjm_sub128"),
        "synchronous_solver64": ("hjm_sync64", "wave64"),
        "hybrid_schedule64": ("hjm_sub64", "hjm_sync64"),
        "combined_solver128": ("hjm_sub128", "wave128"),
    }
    if quantum_pressure:
        pairs["quantum_pressure_only64"] = ("hjm_qp64", "hjm_sync64")
        pairs["quantum_pressure_vs_wave64"] = ("hjm_qp64", "wave64")
    comparisons = {}
    for label, limit in (("full", None), ("modes_le_8", 8), ("modes_le_16", 16)):
        response, final = changes, final_forces
        if limit is not None:
            response = {name: lowpass_force(force, limit) for name, force in changes.items()}
            final = {name: lowpass_force(force, limit) for name, force in final_forces.items()}
        comparisons[label] = {
            key: dict(force_change=compare_regions(response[left], response[right], masks,
                                                   normalization=response["wave128"]),
                      final_force=compare_regions(final[left], final[right], masks,
                                                  normalization=final["wave128"]))
            for key, (left, right) in pairs.items()
        }
        comparisons[label]["spatial_interaction"] = dict(
            force_change=compare_regions(response["hjm_sub64"]-response["wave64"],
                                         response["hjm_sub128"]-response["wave128"], masks,
                                         normalization=response["wave128"]),
            final_force=compare_regions(final["hjm_sub64"]-final["wave64"],
                                        final["hjm_sub128"]-final["wave128"], masks,
                                        normalization=final["wave128"]),
        )
    return dict(endpoint=endpoint, report_level=LEVEL, common_parent_steps=True,
                histories=histories, comparisons=comparisons)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("endpoint", type=float)
    parser.add_argument("--spectral-bands", action="store_true")
    parser.add_argument("--subcycle", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--temporal", action="store_true")
    mode.add_argument("--spatial", action="store_true")
    mode.add_argument("--wave-controls", action="store_true")
    parser.add_argument("--sources", action="store_true", help="Decompose the spatial force comparison")
    parser.add_argument("--quantum-pressure", action="store_true", help="Include a matched QP-on HJM run")
    args = parser.parse_args()
    if args.sources and not args.spatial:
        parser.error("--sources requires --spatial")
    if args.quantum_pressure and not args.wave_controls:
        parser.error("--quantum-pressure requires --wave-controls")
    if args.temporal:
        result = compare_temporal(args.root, args.endpoint)
    elif args.spatial:
        result = compare_spatial(args.root, args.endpoint, sources=args.sources)
    elif args.wave_controls:
        result = compare_wave_controls(args.root, args.endpoint, quantum_pressure=args.quantum_pressure)
    else:
        result = compare(args.root, args.endpoint, spectral_bands=args.spectral_bands, subcycle=args.subcycle)
    print(json.dumps(result, indent=2, allow_nan=False))
