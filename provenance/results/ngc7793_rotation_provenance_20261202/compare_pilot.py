#!/usr/bin/env python3
"""Compare saved NGC 7793 predictions against H-alpha and H I at shared radii."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, median


VELOCITY_COLUMNS = {"qumond": "vqumond_compiled_km_s", "nfw": "vnfw_heldout_km_s"}
OBSERVATION_COLUMNS = {"halpha": "halpha_velocity_km_s", "hi": "hi_velocity_km_s"}


def rms(samples):
    return math.sqrt(mean(sample**2 for sample in samples))


def compare(crosswalk_path, pilot_path):
    crosswalk = json.loads(crosswalk_path.read_text())
    common_radii = {row["radius_arcsec"]: row for row in crosswalk["halpha_and_hi_at_common_angular_radii"]}
    with pilot_path.open(newline="") as stream:
        pilot = {float(row["radius_kpc"]): row for row in csv.DictReader(stream)}
    if set(pilot) != {row["sparc_radius_kpc"] for row in crosswalk["crosswalk"] if row["used_in_compiled_pilot"]}:
        raise ValueError("Compiled prediction radii do not match the pilot identified in the crosswalk")

    rows = []
    for match in crosswalk["crosswalk"]:
        radius = match["sparc_radius_kpc"]
        arcsec = match["primary_radius_arcsec"]
        if radius not in pilot or arcsec not in common_radii:
            continue
        prediction = pilot[radius]
        if (float(prediction["vobs_km_s"]) != match["sparc_speed_km_s"]
                or float(prediction["vobs_error_km_s"]) != match["shared_quoted_error_km_s"]):
            raise ValueError(f"Unexpected original pilot observations at {radius} kpc")
        values = {model: float(prediction[column]) for model, column in VELOCITY_COLUMNS.items()}
        obs = common_radii[arcsec]
        residuals = {}
        for model, speed in values.items():
            residuals[model] = {
                tracer: {"speed_km_s": speed - obs[column], "log_acceleration_dex": 2 * math.log10(speed / obs[column])}
                for tracer, column in OBSERVATION_COLUMNS.items()
            }
        rows.append({**obs, "pilot_radius_kpc": radius, "original_fold": int(prediction["fold"]),
                     "pilot_prediction_km_s": values, "residual_model_minus_observation": residuals})

    bands = {}
    for label, selected in (("all_shared_pilot_radii", rows),
                            ("outer_pilot_radii_at_or_beyond_240_arcsec",
                             [row for row in rows if row["radius_arcsec"] >= 240])):
        comparisons = {}
        for model in VELOCITY_COLUMNS:
            for tracer in OBSERVATION_COLUMNS:
                res = [row["residual_model_minus_observation"][model][tracer] for row in selected]
                comparisons[f"{model}_vs_{tracer}"] = {
                    "mean_speed_residual_km_s": mean(row["speed_km_s"] for row in res),
                    "rms_speed_residual_km_s": rms(row["speed_km_s"] for row in res),
                    "rms_log_acceleration_residual_dex": rms(row["log_acceleration_dex"] for row in res),
                }
        shifts = [2 * math.log10(row["hi_velocity_km_s"] / row["halpha_velocity_km_s"]) for row in selected]
        bands[label] = {"point_count": len(selected), "median_hi_minus_halpha_log_acceleration_dex": median(shifts),
                        "largest_absolute_hi_minus_halpha_log_acceleration_dex": max(map(abs, shifts)),
                        "predictions": comparisons}
    return {"input_sha256": {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                             for path in (crosswalk_path, pilot_path)},
            "bands": bands, "matched_rows": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("holdout_csv", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = compare(Path(__file__).with_name("summary.json"), args.holdout_csv)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
