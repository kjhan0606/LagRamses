"""Conditional sample-size forecasts for preselected SPARC acceleration contrasts."""

import argparse
import csv
from hashlib import file_digest
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.special import ndtr, ndtri

from ngc2403_radial_contrast import contrast_weights


SCREEN = Path(__file__).resolve().parents[1] / "results" / "sparc_baryon_feature_screen_20261203"
PILOTS = {"NGC2403", "NGC7793", "DDO154", "NGC2976", "ESO444-G084"}
SIGNIFICANCE = 0.05
TARGET_POWER = 0.8
INJECTED_DIFFERENCES = (0.02, 0.04, 0.06)
ADDITIONAL_INDEPENDENT = (0.0, 0.02, 0.04)
SHARED_OFFSET = (0.0, 0.01, 0.02)


def sha256(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def read_candidates(rotmod):
    manifest = {name: digest for digest, name in (line.split() for line in (SCREEN / "sparc.sha256").read_text().splitlines())}
    expected = manifest["Rotmod_LTG_official.zip"]
    if sha256(rotmod) != expected:
        raise ValueError("The rotation-model archive does not match the baryonic feature screen")
    ranking_file = SCREEN / "ranking.csv"
    with ranking_file.open(newline="") as table:
        ranked = list(csv.DictReader(table))
    if len(ranked) != len({row["galaxy"] for row in ranked}):
        raise ValueError("Expected one preselected triplet per galaxy")
    selected, rejected = [], {}
    with ZipFile(rotmod) as archive:
        files = {Path(name).name.removesuffix("_rotmod.dat"): name for name in archive.namelist()
                 if name.endswith("_rotmod.dat")}
        for row in ranked:
            name = row["galaxy"]
            if name in PILOTS:
                continue
            radii = np.array([float(row[f"r_{side}_kpc"]) for side in ("left", "center", "right")])
            with archive.open(files[name]) as file:
                data = np.loadtxt(file, usecols=(0, 1, 2), ndmin=2)
            index = np.searchsorted(data[:, 0], radii)
            np.testing.assert_array_equal(data[index, 0], radii)
            velocity, error = data[index, 1:3].T
            if not np.all(np.isfinite(velocity) & np.isfinite(error) & (velocity > 0) & (error > 0)):
                raise ValueError(f"Invalid rotation speed or uncertainty for {name}")
            fraction = error / velocity
            if np.any(fraction > 0.1):
                rejected[name] = fraction.tolist()
                continue
            _, weights = contrast_weights(np.log10(radii), 1)
            contributions = np.abs(2 * weights[0] * fraction / np.log(10))
            selected.append({
                "galaxy": name,
                "ranked_baryonic_score_dex": float(row["min_abs_dex"]),
                "triplet_kpc": radii.tolist(),
                "quoted_fractional_velocity_error": fraction.tolist(),
                "sigma_diagonal_dex": float(np.linalg.norm(contributions)),
                "sigma_max_over_radial_correlations_dex": float(contributions.sum()),
            })
    return selected, rejected, len(ranked), {"rotation_model_archive": expected, "baryonic_ranking": sha256(ranking_file)}


def two_sided_power(effect_over_standard_error):
    critical = ndtri(1 - SIGNIFICANCE / 2)
    return ndtr(effect_over_standard_error - critical) + ndtr(-critical - effect_over_standard_error)


def forecast(selected):
    cases = []
    for key in ("sigma_diagonal_dex", "sigma_max_over_radial_correlations_dex"):
        sigma = np.array([entry[key] for entry in selected])
        for scatter in ADDITIONAL_INDEPENDENT:
            precision = np.cumsum(1 / (sigma**2 + scatter**2))
            for common in SHARED_OFFSET:
                error = np.sqrt(1 / precision + common**2)
                for effect in INJECTED_DIFFERENCES:
                    power = two_sided_power(effect / error)
                    accept = np.flatnonzero(power >= TARGET_POWER)
                    cases.append({
                        "radial_error_case": key,
                        "independent_extra_scatter_dex": scatter,
                        "shared_offset_sigma_dex": common,
                        "injected_signed_separation_dex": effect,
                        "power_using_all_eligible_galaxies": float(power[-1]),
                        "minimum_ranked_prefix_size_for_target_power": int(accept[0]) + 1 if len(accept) else None,
                        "power_limit_as_independent_precision_increases": float(two_sided_power(effect / common))
                        if common > 0 else 1.0,
                    })
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rotmod_archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    selected, rejected, n_ranked, hashes = read_candidates(args.rotmod_archive)
    report = {
        "scope": "Illustrative Gaussian power for equal signed injected contrasts and one preselected triplet per galaxy",
        "significance_two_sided": SIGNIFICANCE,
        "target_power": TARGET_POWER,
        "inputs_sha256": hashes,
        "number_ranked": n_ranked,
        "excluded_pilots_or_audited_galaxies": sorted(PILOTS),
        "failed_fractional_velocity_error_cut": rejected,
        "planning_pool_in_baryonic_rank_order": selected,
        "power_scenarios": forecast(selected),
    }
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
