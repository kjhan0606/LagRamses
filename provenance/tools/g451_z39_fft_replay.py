"""Compare the QUMOND solver on the original G451 zoom at fixed MPI layout."""

import json
from pathlib import Path
import re
import sys

import numpy as np

from check_qumond_cosmo_step import records
from g451_regrid import compare_samples


def history(log, count=3, *, start=779, leaves=48_640_530):
    """Check the saved-domain restart and the completed integration clocks."""
    for marker in ("Run completed", "FFTW3 CPU direct Poisson solver enabled",
                   "HDF5: streaming restore with saved Hilbert ownership",
                   "STELLAR_SOURCE_RESTART_IDENTITY_PASS"):
        if marker not in log:
            raise ValueError(f"Missing native replay marker: {marker}")
    steps = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    np.testing.assert_array_equal(steps[:, 0], np.arange(start, start + count))
    np.testing.assert_allclose(steps[:, 3], 0.0425, rtol=0, atol=1e-12)
    meshes = records(log, "RAR_QUMOND_MPI_REGRID_V1", 4)
    fields = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    inventories = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", log)
    gas = records(inventories, "RAR_GLOBAL_INVENTORY_V1after_native_birth", 34)
    np.testing.assert_array_equal(gas[:, 0], steps[:, 0])
    timings = np.asarray([float(value) for value in re.findall(
        r"Time elapsed since last coarse step:\s+([0-9.]+) s", log)])
    if (len(timings) != count or np.any(timings <= 0)
            or len(fields) != 1 + 2 * count + len(meshes)
            or fields[0, 2] != leaves or fields[-1, 0] != steps[-1, 0]):
        raise ValueError("The replay has an unexpected mesh history or number of completed steps")
    if (np.max(abs(fields[:, 5:7])) > 1e-9 or np.max(abs(fields[:, 7])) > 1e-12
            or np.any(gas[:, [3, 7, 21]] <= 0) or np.any(gas[:, 23:])
            or not np.isfinite(fields).all() or not np.isfinite(gas).all()):
        raise ValueError("A published gravity solve or the pre-stellar gas inventory failed its check")
    return steps, meshes, fields, gas, timings


def check_remapping(log, steps, meshes, enabled):
    """Trace each new guess to the old mesh and the immediately preceding gas state."""
    guesses = records(log, "RAR_QUMOND_REGRID_GUESS_V1", 2)
    saved = records(log, "RAR_QUMOND_REGRID_GAS_HISTORY_V1", 2)
    used = records(log, "RAR_QUMOND_REGRID_SECANT_V1", 4)
    if enabled:
        if len(meshes) < 2 or not len(used):
            raise ValueError("No repeated regrid with a saved gas increment")
        # A changed density invalidates this predictor. This particular control
        # tests an unchanged pre-stellar source at every same-time refresh.
        np.testing.assert_allclose(guesses, meshes[:, :2], rtol=0, atol=1e-11)
        np.testing.assert_allclose(saved, guesses, rtol=0, atol=1e-11)
        following = steps[np.isin(steps[:, 0] - 1, saved[:, 0])]
        np.testing.assert_allclose(used[:, :3], following[:, [0, 2, 1]], rtol=0, atol=1e-11)
        np.testing.assert_allclose(used[:, 3], 1., rtol=0, atol=1e-11)
    elif len(guesses) or len(saved) or len(used):
        raise ValueError("A control run remapped its Poisson guesses")
    return {"remaps": len(guesses), "saved_increments": len(saved), "used_increments": len(used)}


def route_summary(routes, solves, enabled):
    """Count stencil values, including local copies. Counts are not network traffic."""
    if not enabled:
        if any(len(row) for row in routes):
            raise ValueError("unexpected sparse routing in control")
        return {}
    if len(routes) != 64 or solves < 1 or any(r.shape != (solves, 4) for r in routes):
        raise ValueError("missing sparse routing evidence")
    counts = np.stack(routes)
    if (not np.isfinite(counts).all() or np.any(counts != np.floor(counts)) or
            np.any(counts[:, :, 0] != 256) or np.any(counts[:, :, 1:] <= 0) or
            np.any(counts[:, :, 1] > 256**3)):
        raise ValueError("invalid sparse FFT count")
    totals = counts.astype(np.int64).sum(axis=0)
    if (np.any(totals[:, 1] != totals[:, 2]) or np.any(totals[:, 3] != 256**3)
            or np.any(totals[:, 1] < totals[:, 3])):
        raise ValueError("unbalanced FFT exchange")
    return dict(requests_per_solve=totals[:, 1].tolist(),
                fraction_of_full_return=(totals[:, 1] / (64*256**3)).tolist())


def arm(path, *, start=779, leaves=48_640_530):
    """Collect matched timings and the deterministic field sample from each rank."""
    main_log = (path / "rank_0.log").read_text()
    steps, meshes, fields, gas, timings = history(main_log, start=start, leaves=leaves)
    remapping = check_remapping(main_log, steps, meshes, path.name.startswith("remap_"))
    samples, profiles, setups, placement, routes = [], [], [], [], []
    expected_iterations = fields[:, 3:5].ravel()
    expected_iterations = expected_iterations[expected_iterations > 0]
    for rank in range(64):
        log = (path / f"rank_{rank}.log").read_text()
        host, task, mask = re.findall(r"^G451_(?:FFT|REMAP|SPARSE)_CPU_PLACEMENT_V1 (\S+) (\d+) ([\d,-]+)$", log, re.M)[0]
        if int(task) != rank:
            raise ValueError(f"Unexpected Slurm task in {path}, rank {rank}")
        placement.append([host, mask])
        sample = records(log, "RAR_QUMOND_GUESS_SAMPLE_V1", 13)
        if not 0 < len(sample) <= 256 * len(fields) or not np.isfinite(sample).all():
            raise ValueError(f"Invalid field samples in {path}, rank {rank}")
        if np.any(sample[:, 7] <= 0) or np.any((sample[:, 4:7] < 0) | (sample[:, 4:7] >= 1)):
            raise ValueError(f"Invalid gas density or sample coordinates in {path}, rank {rank}")
        samples.append(sample)
        profile = records(log, "RAR_QUMOND_GMRES_PROFILE_V1", 6)
        np.testing.assert_array_equal(profile[:, 1], expected_iterations)
        if not np.isfinite(profile).all() or np.any(profile[:, 2] <= 0) or np.any(profile[:, 3:] < 0):
            raise ValueError("invalid GMRES timing")
        profiles.append(profile[:, 2:].sum(axis=0))
        routes.append(records(log, "RAR_QUMOND_SPARSE_FFT_V1", 4))
        setup = records(log, "RAR_QUMOND_FFT_SETUP_V1", 2)
        expected_setups = len(fields) if path.name.startswith("shared_") else 0
        if len(setup) != expected_setups:
            raise ValueError(f"Unexpected FFT setup count in {path}, rank {rank}")
        setups.append(setup[:, 1].sum())
    profile_totals = np.max(profiles, axis=0).tolist()
    summary = {
        "wall_seconds": float((path / "timing.txt").read_text().splitlines()[-1]),
        "step_seconds": timings.tolist(), "warm_step_seconds": float(timings[1:].mean()),
        "max_relative_residual": float(np.max(abs(fields[:, 5:7]))),
        "publications": len(fields), "linear_iterations": int(expected_iterations.sum()),
        "max_rank_fft_setup_seconds": max(setups),
        "max_rank_gmres_seconds": profile_totals[0],
        "max_rank_preconditioner_seconds": profile_totals[1],
        "rank_placement": placement, **remapping,
        "max_phantom_imbalance": float(np.max(abs(fields[:, 7]))),
    }
    summary.update(route_summary(routes, 2*len(fields), path.name.startswith("sparse_")))
    if not np.isfinite(summary["wall_seconds"]) or summary["wall_seconds"] <= 0:
        raise ValueError("Invalid wall time")
    return steps, meshes, fields, gas, np.concatenate(samples), summary


def comparison(root, variant="shared", *, start=779, leaves=48_640_530, redshift=39):
    if redshift == 39:
        if start != 779 or leaves != 48_640_530:
            raise ValueError("wrong redshift 39 checkpoint")
    elif redshift != 29 or variant != "remap" or not 779 < start <= 1291 or leaves < 256**3:
        raise ValueError("unsupported restart")
    if variant not in {"shared", "remap", "sparse"}:
        raise ValueError("Unknown G451 solver comparison")
    names = ("reference_first", f"{variant}_first", f"{variant}_second", "reference_second")
    runs = {name: arm(root / name, start=start, leaves=leaves) for name in names}
    steps, meshes, fields, gas, samples, _ = runs["reference_first"]
    cells = np.genfromtxt(root / "parent_cells.csv.gz", names=True, delimiter=",")
    target = np.zeros((256,)*3, dtype=bool)
    target[tuple(cells[key].astype(int) for key in ("ix", "iy", "iz"))] = True
    if target.sum() != 2015:
        raise ValueError("Incomplete original zoom region")
    tagged = target[tuple(np.floor(samples[:, 4:7]*256).astype(int).T)]
    agreement = {}
    for name in names[1:]:
        t, mesh, field, inventory, other, timings = runs[name]
        if timings["rank_placement"] != runs["reference_first"][-1]["rank_placement"]:
            raise ValueError(f"Slurm CPU placement differs between replay arms: {name}")
        np.testing.assert_array_equal(mesh, meshes)
        if variant == "remap" and name.startswith("remap_"):
            # The guess can change iteration counts and the last digits of
            # conserved masses. Epochs, mesh histories and sample IDs must match.
            np.testing.assert_array_equal(t[:, :4], steps[:, :4])
            np.testing.assert_allclose(t[:, 4], steps[:, 4], rtol=1e-12, atol=0)
            np.testing.assert_array_equal(field[:, :3], fields[:, :3])
        else:
            np.testing.assert_array_equal(t, steps)
            np.testing.assert_array_equal(field[:, :5], fields[:, :5])
        np.testing.assert_array_equal(inventory[:, [0, 1, 2, 22]], gas[:, [0, 1, 2, 22]])
        np.testing.assert_array_equal(other[:, :7], samples[:, :7])
        np.testing.assert_allclose(inventory[:, [3, 7, 21]], gas[:, [3, 7, 21]], rtol=1e-7, atol=0)
        np.testing.assert_allclose(field[:, 9], fields[:, 9], rtol=1e-7, atol=0)
        whole = compare_samples(samples, other)
        zoom = compare_samples(samples[tagged], other[tagged])
        if any(item["max_force_difference_over_rms"] > 1e-7 or item["relative_rms_density"] > 1e-7
               for item in (whole, zoom)):
            raise ValueError(f"Field samples differ outside the established replay tolerance: {name}")
        agreement[name] = {"volume": whole, "zoom": zoom}
        if variant in ("remap", "sparse"):
            agreement[name]["max_relative_mass_energy_tracer_change"] = np.max(
                abs(inventory[:, [3, 7, 21]] / gas[:, [3, 7, 21]] - 1), axis=0).tolist()
            agreement[name]["by_epoch"] = epoch_errors(samples, other, tagged, fields)
    if variant == "sparse":
        for name in names:
            active = name.startswith("sparse_")
            settings = (root / name / "runtime.txt").read_text().splitlines()
            if [v for v in settings if v.startswith("RAR_QUMOND_SPARSE_FFT=")] != [
                    f"RAR_QUMOND_SPARSE_FFT={int(active)}"]:
                raise ValueError("unexpected sparse setting")
            if active and runs[name][-1]["requests_per_solve"] != runs["sparse_first"][-1]["requests_per_solve"]:
                raise ValueError("routing differs between repetitions")
    timing = {name: runs[name][-1] for name in names}
    ratios = [timing[f"reference_{order}"]["warm_step_seconds"] / timing[f"{variant}_{order}"]["warm_step_seconds"]
              for order in ("first", "second")]
    return {"variant": variant, "checkpoint_redshift": redshift, "ranks": 64, "status": "verified",
            "completed_steps": [int(n) for n in steps[:, 0]], "final_scale_factor": float(gas[-1, 1]),
            "arms": timing, "force_agreement_against_first_reference": agreement,
            "warm_step_speedup_per_order": ratios, "warm_step_median_speedup": float(np.median(ratios)),
            "new_snapshots": 0, "new_backups": 0}


def epoch_errors(reference, trial, tagged, fields):
    """Prevent a short or spatially confined error from being averaged away."""
    keys = np.unique(reference[:, :3], axis=0)
    for step, time in fields[:, :2]:
        if not np.any((keys[:, 0] == step) & (abs(keys[:, 2] - time) < 1e-11)):
            raise ValueError("Missing gravity epoch in sample")
    rows = []
    for key in keys:
        group = np.all(reference[:, :3] == key, axis=1)
        row = {"step": int(key[0]), "generation": int(key[1]), "time": float(key[2])}
        for label, select in (("volume", group), ("zoom", group & tagged)):
            result = compare_samples(reference[select], trial[select])
            if result["max_force_difference_over_rms"] > 1e-7 or result["relative_rms_density"] > 1e-7:
                raise ValueError(f"{label} field mismatch at {key.tolist()}")
            row[label] = result
        rows.append(row)
    return rows


if __name__ == "__main__":
    print(json.dumps(comparison(Path(sys.argv[1]), *sys.argv[2:]), indent=2, allow_nan=False))
