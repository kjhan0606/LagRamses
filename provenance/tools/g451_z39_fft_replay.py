"""Compare the QUMOND solver on the original z=39 G451 zoom at fixed MPI layout."""

import json
from pathlib import Path
import re
import sys

import numpy as np

from check_qumond_cosmo_step import records
from g451_regrid import compare_samples


def history(log, count=3):
    """Check the saved-domain restart and the completed integration clocks."""
    for marker in ("Run completed", "FFTW3 CPU direct Poisson solver enabled",
                   "HDF5: streaming restore with saved Hilbert ownership",
                   "STELLAR_SOURCE_RESTART_IDENTITY_PASS"):
        if marker not in log:
            raise ValueError(f"Missing native replay marker: {marker}")
    steps = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    np.testing.assert_array_equal(steps[:, 0], np.arange(779, 779 + count))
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
            or fields[0, 2] != 48_640_530 or fields[-1, 0] != steps[-1, 0]):
        raise ValueError("The replay has an unexpected mesh history or number of completed steps")
    if (np.max(abs(fields[:, 5:7])) > 1e-9 or np.max(abs(fields[:, 7])) > 1e-12
            or np.any(gas[:, [3, 7, 21]] <= 0) or np.any(gas[:, 23:])
            or not np.isfinite(fields).all() or not np.isfinite(gas).all()):
        raise ValueError("A published gravity solve or the pre-stellar gas inventory failed its check")
    return steps, meshes, fields, gas, timings


def arm(path):
    """Collect matched timings and the deterministic field sample from each rank."""
    steps, meshes, fields, gas, timings = history((path / "rank_0.log").read_text())
    samples, profiles, setups, placement = [], [], [], []
    expected_iterations = fields[:, 3:5].ravel()
    expected_iterations = expected_iterations[expected_iterations > 0]
    for rank in range(64):
        log = (path / f"rank_{rank}.log").read_text()
        host, task, mask = re.findall(r"^G451_FFT_CPU_PLACEMENT_V1 (\S+) (\d+) ([\d,-]+)$", log, re.M)[0]
        if int(task) != rank:
            raise ValueError(f"Unexpected Slurm task in {path}, rank {rank}")
        placement.append([host, mask])
        sample = records(log, "RAR_QUMOND_GUESS_SAMPLE_V1", 13)
        if not 0 < len(sample) <= 256 * len(fields) or not np.isfinite(sample).all():
            raise ValueError(f"Invalid field samples in {path}, rank {rank}")
        samples.append(sample)
        profile = records(log, "RAR_QUMOND_GMRES_PROFILE_V1", 6)
        np.testing.assert_array_equal(profile[:, 1], expected_iterations)
        profiles.append(profile[:, 2:].sum(axis=0))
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
        "rank_placement": placement,
    }
    return steps, meshes, fields, gas, np.concatenate(samples), summary


def comparison(root):
    names = ("reference_first", "shared_first", "shared_second", "reference_second")
    runs = {name: arm(root / name) for name in names}
    steps, meshes, fields, gas, samples, _ = runs["reference_first"]
    cells = np.genfromtxt(root / "parent_cells.csv.gz", names=True, delimiter=",")
    target = np.zeros((256,)*3, dtype=bool)
    target[tuple(cells[key].astype(int) for key in ("ix", "iy", "iz"))] = True
    tagged = target[tuple(np.floor(samples[:, 4:7]*256).astype(int).T)]
    agreement = {}
    for name in names[1:]:
        t, mesh, field, inventory, other, timings = runs[name]
        if timings["rank_placement"] != runs["reference_first"][-1]["rank_placement"]:
            raise ValueError(f"Slurm CPU placement differs between replay arms: {name}")
        np.testing.assert_array_equal(t, steps)
        np.testing.assert_array_equal(mesh, meshes)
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
    timing = {name: runs[name][-1] for name in names}
    ratios = [timing[f"reference_{order}"]["warm_step_seconds"] / timing[f"shared_{order}"]["warm_step_seconds"]
              for order in ("first", "second")]
    return {"checkpoint_redshift": 39, "ranks": 64, "status": "verified",
            "completed_steps": [int(n) for n in steps[:, 0]], "final_scale_factor": float(gas[-1, 1]),
            "arms": timing, "force_agreement_against_first_reference": agreement,
            "warm_step_speedup_per_order": ratios, "warm_step_median_speedup": float(np.median(ratios)),
            "new_snapshots": 0, "new_backups": 0}


if __name__ == "__main__":
    print(json.dumps(comparison(Path(sys.argv[1])), indent=2, allow_nan=False))
