"""Repeat the rotation selection on archived G451 gas-ring measurements."""

import csv
import json
import math
from pathlib import Path

from g451_rotation_extent import streaming_intervals
from ramses_snapshot_units import expansion_rate_kms_per_kpc
from zoom_paired_ages import read_info


def load(name):
    return json.loads(Path(name).read_text())


def measure(epoch, model, frames, aexp, hubble, profiles):
    """Use the original ring centres, density weights and resolution cuts."""
    if len(frames["profiles"]) != profiles:
        raise ValueError(f"Unexpected number of {model} gas profiles at {epoch}")
    rows = []
    for centre, profile in frames["profiles"].items():
        rings = profile["rings"]
        if [ring["r_kpc"] for ring in rings] != [.25, .5, 1., 2., 4., 8.]:
            raise ValueError("The archived G451 ring radii differ")
        evaluated = streaming_intervals(rings, hubble_kms_per_kpc=hubble)
        for sample in evaluated["samples"]:
            speed = abs(sample["vphi_kms"])
            radial, dispersion = sample["vr_rms_kms"], sample["sigma_phi_kms"]
            resolved = not {"centre_cell", "radial_resolution"}.intersection(sample["flags"])
            rows.append(dict(
                epoch=epoch, model=model, centre=centre, redshift=1. / aexp - 1.,
                resolved=resolved, outward=sample["vr_mean_proper_kms"] > 0.,
                rotation_dominated=sample["direction"] != 0,
                ratio=speed / max(radial, dispersion) if max(radial, dispersion) > 0. else None,
                radius_proper_kpc=sample["radius_proper_kpc"], vphi_kms=sample["vphi_kms"],
                vr_mean_peculiar_kms=sample["vr_mean_peculiar_kms"],
                vr_rms_peculiar_kms=sample["vr_rms_peculiar_kms"],
                hubble_speed_kms=sample["hubble_speed_kms"],
                vr_mean_proper_kms=sample["vr_mean_proper_kms"], vr_rms_proper_kms=radial,
                sigma_phi_kms=dispersion))
    return rows


def summarize(rows):
    resolved = [row for row in rows if row["resolved"]]
    ratios = [row["ratio"] for row in resolved if row["ratio"] is not None]
    return dict(rings=len(rows), resolved=len(resolved), resolved_outward=sum(row["outward"] for row in resolved),
                resolved_rotation_dominated=sum(row["rotation_dominated"] for row in resolved),
                max_resolved_ratio=max(ratios, default=None))


def main():
    earlier, geometry = load("centre_rings.json"), load("spheres.json")
    common = load("paired_z49.json")
    late = load("qumond_z39.json")["qumond"]
    records = []
    for model, count in (("l", 2), ("q", 4)):
        frames = {epoch: earlier[epoch][model] for epoch in ("epoch", "resume", "extend")}
        frames["z49"] = common["centre_rings"][model]
        for epoch, sample in frames.items():
            metadata = geometry[epoch][model] if epoch != "z49" else common["spheres"][model]
            aexp, hubble = metadata["epoch"], metadata["H_kms_per_kpc"]
            if epoch == "z49" and not math.isclose(aexp, common["conditions"][model]["aexp"], rel_tol=1e-12):
                raise ValueError("The redshift-49 geometry used a different snapshot")
            records.extend(measure(epoch, model, sample, aexp, hubble, count))
    h = read_info(Path("qumond_z39_info.txt"))
    if not math.isclose(h["aexp"], late["state"]["aexp"], rel_tol=1e-12):
        raise ValueError("The redshift-39 header used a different snapshot")
    rate = expansion_rate_kms_per_kpc(*(h[key] for key in ("aexp", "H0", "omega_m", "omega_l", "omega_k")))
    records.extend(measure("z39", "q", late["frames"], h["aexp"], rate, 3))
    by_epoch = {epoch: {m: summarize([r for r in records if r["epoch"] == epoch and r["model"] == m])
                        for m in models}
                for epoch, models in (("epoch", "lq"), ("resume", "lq"), ("extend", "lq"),
                                      ("z49", "lq"), ("z39", "q"))}
    paired = summarize([row for row in records if row["epoch"] != "z39"])
    if paired["rings"] != 144 or by_epoch["z39"]["q"]["rings"] != 18:
        raise ValueError("Incomplete archived G451 sample")
    with Path("rings.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    print(json.dumps(dict(paired=paired, by_epoch=by_epoch), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
