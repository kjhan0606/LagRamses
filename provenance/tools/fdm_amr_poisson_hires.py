"""Compare corrected high-resolution AMR to the matched uniform 256 cubed run."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_erosion

from check_fdm_clock import audit
from fdm_amr_composite_native import check_composite_records, snap
from fdm_amr_interface import compare_regions, fields, lowpass_force, regions
from fdm_amr_poisson_background import field_stats, laplacian, read
from fdm_amr_seed_phase_control import parent_clock, snapshot
from fdm_timestep_convergence import poisson_force
from fdm_uniform_projection import projection


def verify_background(lines):
    means, levels = {}, {}
    for line in lines:
        if "RAR_FDM_POISSON_BACKGROUND_V1" not in line:
            continue
        step, level, cycle, value = line.split("RAR_FDM_POISSON_BACKGROUND_V1", 1)[1].split()
        step, level, cycle, value = int(step), int(level), int(cycle), float(value)
        if level == 7:
            means[step] = value
        if level not in (7, 8) or cycle != 1 or not 0.999999 < value < 1.000001 or means.get(step) != value:
            raise ValueError(f"Incorrect AMR background at step {step}, level {level}")
        levels.setdefault(step, set()).add(level)
    if any(levels.get(step) != {7, 8} for step in range(13)):
        raise ValueError("Missing completed same-epoch base or fine Poisson assembly")
    return means


def fine_source(path):
    header, data = read(path)
    phi = data["phi"]
    keep = binary_erosion(np.isfinite(phi), iterations=2)
    density = data["gas"][keep]+data["wave"][keep]
    source = laplacian(phi)[keep]/(1.5*header["aexp"]*header["omega_m"])
    return field_stats(density-source), float(phi[keep].std())


def measure(corrected, original, middle, reference):
    clock_file = (reference / "run.log").read_text().splitlines()
    dt = parent_clock(clock_file, 8)
    ref = tuple(projection(reference, i, 8) for i in (1, 2))
    initial, old_final, new_final = (fields(snapshot(run, i), "composite_wave", fine_level=8)
                                     for run, i in ((original, 1), (original, 2), (corrected, 1)))
    low0, low1 = [snap(middle, i, "composite_wave") for i in (1, 2)]
    if [state[3] for state in (initial, old_final, new_final, low0, low1)] != [0, 13, 13, 0, 13]:
        raise ValueError("Unexpected initial or final AMR step")
    if [item[2] for item in ref] != [0, 13]:
        raise ValueError("Unexpected uniform step")
    mask = initial[2]
    for candidate in (old_final[2], new_final[2], low0[2], low1[2]):
        np.testing.assert_array_equal(candidate, mask)
    expected_a = [float(np.float32(.01)), .0101]
    np.testing.assert_allclose([h["aexp"] for h, _, _ in ref], expected_a, rtol=1e-11, atol=0)
    for state, control in ((initial, ref[0]), (old_final, ref[1]), (new_final, ref[1]),
                           (low0, ref[0]), (low1, ref[1])):
        np.testing.assert_allclose(list(state[0].values()), list(control[0].values()), rtol=1e-11, atol=0)
    lines = (corrected / "run.log").read_text().splitlines()
    clocks = audit(lines, 7, 13)
    if (not clocks["matched"] or set(clocks["levels"]) != {7, 8}
            or any(v["representation"] != "wave" or v["calls"] != 13 for v in clocks["levels"].values())):
        raise ValueError("Incorrect gas-wave clocks")
    np.testing.assert_allclose(parent_clock(lines, 7), dt, rtol=1e-10, atol=1e-13)
    mark = [int(line.split()[-1]) for line in lines if "RAR_FDM_INTERPOLATE_SEED_PHASE_V1" in line]
    if mark != [262144]:
        raise ValueError("Unexpected fine-grid phase support")
    background_mean = verify_background(lines)
    old_background, old_phi_std = fine_source(snapshot(original, 2))
    new_background, new_phi_std = fine_source(snapshot(corrected, 1))
    np.testing.assert_allclose(new_background["mean"], 1, rtol=0, atol=2e-5)
    d0, d1 = initial[1], new_final[1]
    mass_error = (d1-d0).mean(axis=(1, 2, 3))
    np.testing.assert_allclose(mass_error, 0, atol=1e-10, rtol=0)
    drift = check_composite_records(lines, dt[:, 2], 128, (d1-d0)[1, mask].sum()/mask.size)
    volumes = regions(mask)
    controls = {"uniform256": (ref[0], ref[1]), "uncorrected128": (initial, old_final),
                "corrected128": (initial, new_final), "corrected64": (low0, low1)}
    forces = {name: tuple(poisson_force(record[1].sum(axis=0), record[0]) for record in pair)
              for name, pair in controls.items()}
    values = {}
    for band, cutoff in (("full", None), ("modes_le_8", 8)):
        band_force = forces if cutoff is None else {
            name: tuple(lowpass_force(force, cutoff) for force in pair) for name, pair in forces.items()}
        a, b = band_force["uniform256"]
        values[band] = {}
        for name in ("uncorrected128", "corrected128", "corrected64"):
            g0, g1 = band_force[name]
            values[band][name] = dict(
                initial=compare_regions(g0, a, volumes, normalization=b),
                final=compare_regions(g1, b, volumes),
                change=compare_regions(g1-g0, b-a, volumes, normalization=b))
    return dict(steps=13, initial_amr_density="original archived density at identical initial conditions",
                backgrounds=background_mean, old_inferred=old_background, new_inferred=new_background,
                old_fine_phi_rms=old_phi_std, new_fine_phi_rms=new_phi_std,
                mass_change=mass_error.tolist(), drift=drift, force=values)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    names = ("corrected", "original", "middle", "reference")
    for name in names:
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    print(json.dumps(measure(*(getattr(args, name) for name in names)), indent=2, allow_nan=False))
