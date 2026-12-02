#!/usr/bin/env python3
"""Compare the DDO 154 external-field response across matched baryon sources."""

import argparse
import csv
from hashlib import file_digest
import json
import math
from pathlib import Path


PRODUCTS = (
    "analysis.json", "source_contract.json", "observations.sha256",
    "rotation_curves.csv",
    "star_profile_code.dat", "hi_profile_code.dat",
)
VARIANTS = {
    "ml070": {"stellar_mass_to_light", "stellar_mass_msun"},
    "thick_hi": {"gas_exp_scaleheight_code"},
}
ISOLATED = "qumond"
NEWTONIAN = "newtonian"


def verify_product(root, name, manifest):
    with (root / name).open("rb") as handle:
        if file_digest(handle, "sha256").hexdigest() != manifest.get(name):
            raise ValueError(f"Checksum mismatch: {root / name}")


def read_run(root, *, require_external=True):
    if (root / "COMPLETE").read_text().strip() != "FIELD_COMPARISON_COMPLETE":
        raise ValueError(f"Field comparison has not completed in {root}")
    manifest = {}
    for line in (root / "artifacts.sha256").read_text().splitlines():
        digest, path = line.split(maxsplit=1)
        manifest[path.removeprefix("./")] = digest
    for name in PRODUCTS:
        verify_product(root, name, manifest)

    report = json.loads((root / "analysis.json").read_text())
    contract = json.loads((root / "source_contract.json").read_text())
    vectors = {model: data["external_newtonian_acceleration_cgs"]
               for model, data in report["gravity_diagnostics"].items()}
    external = set(vectors) - {ISOLATED, NEWTONIAN}
    expected_counts = (4,) if require_external else (0, 4)
    if len(external) not in expected_counts or set(vectors) != {ISOLATED, NEWTONIAN} | external:
        raise ValueError(f"Incomplete Newtonian/QUMOND field cases in {root}")

    curves = {}
    with (root / "rotation_curves.csv").open(newline="") as handle:
        for row in csv.DictReader(handle):
            key = row["observation"], positive(row, "radius_kpc")
            if key in curves:
                raise ValueError(f"Duplicate observation and radius in {root}: {key}")
            curves[key] = (
                positive(row, "vobs_km_s"), positive(row, "vobs_error_km_s"),
                {ISOLATED: positive(row, "v_qumond_km_s"),
                 NEWTONIAN: positive(row, "v_baryon_newton_km_s")},
            )
    if not curves or len(curves) != report["rotation_rows"]:
        raise ValueError(f"Incomplete rotation curves in {root}")
    if external:
        verify_product(root, "external_force_response.csv", manifest)
        with (root / "external_force_response.csv").open(newline="") as handle:
            for row in csv.DictReader(handle):
                key = row["observation"], positive(row, "radius_kpc")
                observed, error, speeds = curves[key]
                model = row["model"]
                if (model not in external or model in speeds or observed != positive(row, "vobs_km_s")
                        or error != positive(row, "vobs_error_km_s")):
                    raise ValueError(f"Unexpected or mismatched external-field row in {root}: {key}, {model}")
                speeds[model] = positive(row, "radial_force_equivalent_speed_km_s")
    if any(speeds.keys() != vectors.keys() for _, _, speeds in curves.values()):
        raise ValueError(f"Missing external-field results in {root}")
    setup = ({key: report[key] for key in ("box_kpc", "mesh", "dx_kpc")},
             vectors, manifest["observations.sha256"], manifest["ramses_final3d"])
    return setup, contract, curves, manifest


def positive(row, column):
    value = float(row[column])
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"Expected a positive finite {column}")
    return value


def acceleration_offset(speed, reference):
    return 2 * math.log10(speed / reference)


def matched_rows(name, reference, variant):
    reference_setup, reference_source, reference_curves, reference_hashes = reference
    variant_setup, variant_source, variant_curves, variant_hashes = variant
    if reference_setup != variant_setup or reference_curves.keys() != variant_curves.keys():
        raise ValueError(f"Unmatched variants for {name}: mesh, executable, field vectors or observations differ")
    box_kpc = reference_setup[0]["box_kpc"]
    if (reference_source["stellar_mass_to_light"] != 0.5
            or reference_source["gas_exp_scaleheight_code"] != 0.2 / box_kpc):
        raise ValueError("Expected the M/L 0.5 and 0.20 kpc reference source")
    if reference_source.keys() != variant_source.keys():
        raise ValueError(f"Source contract fields differ for {name}")
    changed = {key for key in reference_source if variant_source[key] != reference_source[key]}
    stars_changed = reference_hashes["star_profile_code.dat"] != variant_hashes["star_profile_code.dat"]
    trial_ml = 0.7 if name == "ml070" else 0.5
    trial_height = 0.65 if name == "thick_hi" else 0.2
    if (changed != VARIANTS[name] or stars_changed != (name == "ml070")
            or reference_hashes["hi_profile_code.dat"] != variant_hashes["hi_profile_code.dat"]
            or variant_source["stellar_mass_to_light"] != trial_ml
            or variant_source["gas_exp_scaleheight_code"] != trial_height / box_kpc):
        raise ValueError(f"Unexpected source changes for {name}")

    for (observation, radius), (observed, error, base) in reference_curves.items():
        other_observed, other_error, trial = variant_curves[observation, radius]
        if (observed, error) != (other_observed, other_error):
            raise ValueError(f"Observed speed or uncertainty changed at {observation} {radius:g} kpc")
        for model, v_reference in base.items():
            v_variant = trial[model]
            efe_reference = efe_variant = interaction = None
            if model not in (NEWTONIAN, ISOLATED):
                efe_reference = acceleration_offset(v_reference, base[ISOLATED])
                efe_variant = acceleration_offset(v_variant, trial[ISOLATED])
                interaction = efe_variant - efe_reference
            yield {
                "baryon_variant": name, "model": model, "observation": observation,
                "radius_kpc": radius, "vobs_km_s": observed, "vobs_error_km_s": error,
                "reference_force_equivalent_speed_km_s": v_reference,
                "variant_force_equivalent_speed_km_s": v_variant,
                "change_at_fixed_gravity_km_s": v_variant - v_reference,
                "log10_gbar_change_dex": acceleration_offset(trial[NEWTONIAN], base[NEWTONIAN]),
                "log10_g_model_change_dex": acceleration_offset(v_variant, v_reference),
                "reference_log10_g_model_over_gobs_dex": acceleration_offset(v_reference, observed),
                "variant_log10_g_model_over_gobs_dex": acceleration_offset(v_variant, observed),
                "reference_efe_log10_g_over_isolated_dex": efe_reference,
                "variant_efe_log10_g_over_isolated_dex": efe_variant,
                "change_in_efe_response_dex": interaction,
            }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="Completed six-case reference job directory")
    parser.add_argument("output", type=Path, help="New matched-results CSV")
    parser.add_argument("--ml070", type=Path, help="Completed M/L 0.7 six-case job directory")
    parser.add_argument("--thick-hi", type=Path, help="Completed thick H I six-case job directory")
    args = parser.parse_args()
    variants = [(name, getattr(args, name)) for name in VARIANTS if getattr(args, name) is not None]
    if not variants:
        parser.error("Provide --ml070 and/or --thick-hi")
    reference = read_run(args.reference)
    rows = [row for name, root in variants for row in matched_rows(name, reference, read_run(root))]
    with args.output.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
