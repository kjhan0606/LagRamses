"""Measure the outer speed drop in archived NGC 7793 force comparisons."""

import argparse
import json
from pathlib import Path

import numpy as np

from ngc2403_cpu512_radial_holdout import M_PER_KPC, sha256
from ngc2403_external_halo import dm_v2
from ngc7793_outer_holdout import read_inputs
from ngc7793_photometric_halo import RESULTS, compare_curve


FORCE_RUN = "ngc7793_compiled512_nfw_holdout_1273169"
GRID_RUN = "ngc7793_resolution512_1268174"
BOX_RUNS = ("ngc7793_box_1267964", "ngc7793_large_box_1267971")
ML_RUNS = (
    "ngc7793_cpu512_ml_1267999",
    "ngc7793_cpu512_mid_1268006",
    "ngc7793_cpu512_mlouter_1268083",
    "ngc7793_cpu512_quarter_1268090",
)
PHOTOMETRIC = RESULTS / "ngc7793_photometric_halo_20261203" / "summary.json"


def read_archived_pair(root, run):
    folder = root / run
    manifest = {name.removeprefix("./"): digest for digest, name in
                (line.split() for line in (folder / "artifacts.sha256").read_text().splitlines())}
    paths = ("results/radii.csv", "results/summary.json")
    if not (folder / "COMPLETE").is_file() or any(sha256(folder / path) != manifest[path] for path in paths):
        raise ValueError(f"Expected a completed result with verified files in {run}")
    rows = np.genfromtxt(folder / paths[0], delimiter=",", names=True)
    summary = json.loads((folder / paths[1]).read_text())
    return rows, summary, {path: manifest[path] for path in paths}


def evaluate(root):
    radius, angles, compiled_baryon2, compiled_qumond, _, _, field_hashes = read_inputs(root / FORCE_RUN)
    reference = json.loads(PHOTOMETRIC.read_text())
    if any(reference["inputs_sha256"][key] != digest for key, digest in field_hashes.items()):
        raise ValueError("Photometric predictions and source force table disagree")
    outer_radius = np.asarray(reference["outer_force_radii_kpc"])
    outer = np.searchsorted(radius, outer_radius)
    np.testing.assert_array_equal(radius[outer], outer_radius)
    np.testing.assert_array_equal(angles[outer], reference["outer_angles_arcsec"])
    np.testing.assert_array_equal(compiled_qumond[outer], reference["qumond"]["speed_km_s"])
    observed = {name: np.asarray(speeds) for name, speeds in reference["outer_observations_km_s"].items()}

    grid, grid_meta, grid_hashes = read_archived_pair(root, GRID_RUN)
    np.testing.assert_array_equal(grid["radius_kpc"], radius)
    fine = grid["vqumond_512_km_s"]
    coarse = grid["vqumond_256_km_s"]
    np.testing.assert_allclose(fine, compiled_qumond, rtol=1e-13)
    names = ("star_profile_code.dat", "hi_profile_code.dat")
    source_hashes = {"source_contract.json": grid_meta["fine"]["source_contract_sha256"],
                     **grid_meta["fine"]["source_table_sha256"]}
    if (grid_meta["coarse"]["source_contract_sha256"] != source_hashes["source_contract.json"]
            or grid_meta["coarse"]["source_table_sha256"] != {name: source_hashes[name] for name in names}
            or reference["inputs_sha256"]["source_contract"] != source_hashes["source_contract.json"]):
        raise ValueError("The coarse and fine runs must share the compiled baryonic source")

    def read_matching_source(run):
        rows, summary, hashes = read_archived_pair(root, run)
        inputs = {Path(path).name: value for path, value in summary["input_sha256"].items()}
        if any(inputs[name] != digest for name, digest in source_hashes.items()):
            raise ValueError(f"The source profiles disagree in {run}")
        return rows, summary, hashes

    input_hashes = {FORCE_RUN: field_hashes, GRID_RUN: grid_hashes, "photometric_summary": sha256(PHOTOMETRIC)}
    grid_curves = {"64_kpc_0.25_kpc": coarse[outer], "64_kpc_0.125_kpc": fine[outer]}
    pair_differences = {}
    for run, expected_sides in zip(BOX_RUNS, ((32, 64), (64, 128))):
        rows, summary, input_hashes[run] = read_matching_source(run)
        np.testing.assert_array_equal(rows["radius_kpc"], radius)
        if summary["sides_kpc"] != list(expected_sides) or summary["cell_kpc"] != 0.25:
            raise ValueError(f"Unexpected box or cell sizes in {run}")
        sides = [np.sqrt(rows[f"gq_{side}_m_s2"] * radius * M_PER_KPC) / 1000 for side in expected_sides]
        np.testing.assert_allclose(sides[expected_sides.index(64)], coarse, rtol=1e-13)
        grid_curves.update({f"{side}_kpc_0.25_kpc": speed[outer] for side, speed in zip(expected_sides, sides)})
        pair_differences[run] = sides[1][outer] - sides[0][outer]
    pair_differences[GRID_RUN] = (fine - coarse)[outer]

    halo_squared_speed = {}
    for label, scenarios in reference["nfw_plus_baryons"].items():
        nominal, = [case for case in scenarios if case["stellar_offset_dex"] == case["concentration_offset_dex"] == 0]
        halo_squared_speed[label] = dm_v2(outer_radius, nominal["dmo_m200c_msun"], nominal["r200c_kpc"], nominal["c200c"])

    def score(speed):
        return {"speed_km_s": speed.tolist(), **{name: compare_curve(speed, obs) for name, obs in observed.items()}}

    ml_curves = {}
    for run in ML_RUNS:
        table, _, input_hashes[run] = read_matching_source(run)
        for ml in np.unique(table["stellar_ml"]):
            rows = table[table["stellar_ml"] == ml]
            np.testing.assert_array_equal(rows["radius_kpc"], radius)
            np.testing.assert_array_equal(rows["vobs_km_s"], grid["vobs_km_s"])
            if ml == 0.5:
                np.testing.assert_allclose(rows["vq_km_s"], compiled_qumond, rtol=1e-13)
                np.testing.assert_allclose(rows["gbar_m_s2"] * radius * M_PER_KPC / 1e6,
                                           compiled_baryon2, rtol=1e-13)
            elif ml in ml_curves:
                raise ValueError(f"Unexpected duplicate archive for M/L {ml}")
            baryon2 = rows["gbar_m_s2"][outer] * outer_radius * M_PER_KPC / 1e6
            ml_curves[float(ml)] = {
                "qumond": score(rows["vq_km_s"][outer]),
                **{name: score(np.sqrt(baryon2 + halo2)) for name, halo2 in halo_squared_speed.items()},
            }

    return {
        "outer_angles_arcsec": angles[outer].tolist(),
        "outer_radii_kpc": outer_radius.tolist(),
        "inputs_sha256": input_hashes,
        "baryonic_source_sha256": source_hashes,
        "observed_velocity_km_s": reference["outer_observations_km_s"],
        "grid_controls": {name: score(values) for name, values in grid_curves.items()},
        "grid_pair_larger_box_or_finer_cell_minus_reference_km_s": {
            name: value.tolist() for name, value in pair_differences.items()
        },
        "stellar_mass_to_light": dict(sorted(ml_curves.items())),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analyses", type=Path, help="Root containing the completed RAR analysis directories")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = evaluate(args.analyses)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
