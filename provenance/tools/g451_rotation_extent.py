"""Summarize resolved, same-sense gas streaming from a verified G451 pair."""
import argparse
from itertools import groupby, pairwise
import json
import math
from pathlib import Path


def streaming_intervals(rings, *, hubble_kms_per_kpc=None):
    """Group neighbouring samples with same-sense azimuthal streaming."""
    if hubble_kms_per_kpc is not None and not (
            math.isfinite(hubble_kms_per_kpc) and hubble_kms_per_kpc >= 0):
        raise ValueError("Invalid Hubble rate for G451 streaming")
    samples = []
    previous_radius = 0.
    for ring in rings:
        radius = ring["r_kpc"]
        cell = ring["max_cell_kpc"]
        azimuthal = ring["vphi_kms"]
        radial = ring["vr_rms_kms"]
        dispersion = ring["sigma_phi_kms"]
        if (not all(map(math.isfinite, (radius, cell, azimuthal, radial, dispersion)))
                or radius <= previous_radius or cell <= 0 or min(radial, dispersion) < 0):
            raise ValueError("Invalid gas ring order, scale or velocities")
        previous_radius = radius
        velocities = {}
        if hubble_kms_per_kpc is not None:
            mean = ring["vr_kms"]
            magnitude = abs(mean)
            if not math.isfinite(mean) or (
                    magnitude > radial and not math.isclose(magnitude, radial, rel_tol=1e-12)):
                raise ValueError("Inconsistent peculiar radial velocity moments")
            variance = max(0., (radial - magnitude) * (radial + magnitude))
            hubble = hubble_kms_per_kpc * radius
            proper_mean = mean + hubble
            velocities = dict(vr_mean_peculiar_kms=mean, vr_rms_peculiar_kms=radial,
                              hubble_speed_kms=hubble, vr_mean_proper_kms=proper_mean)
            radial = math.hypot(proper_mean, math.sqrt(variance))
        flags = []
        if ring["centre_hits"]:
            flags.append("centre_cell")
        if radius < 2 * cell:
            flags.append("radial_resolution")
        if abs(azimuthal) <= max(radial, dispersion):
            flags.append("weak_azimuthal_streaming")
        direction = 0 if flags else (1 if azimuthal > 0 else -1)
        samples.append(dict(radius_proper_kpc=radius, vphi_kms=azimuthal, vr_rms_kms=radial,
                            sigma_phi_kms=dispersion, largest_cell_proper_kpc=cell,
                            direction=direction, flags=flags, **velocities))

    spans, isolated = [], []
    # A rejected or counter-rotating sample ends the current radial interval.
    for direction, neighbours in groupby(samples, key=lambda row: row["direction"]):
        if direction == 0:
            continue
        radii = [row["radius_proper_kpc"] for row in neighbours]
        if len(radii) == 1:
            isolated.append(dict(radius_proper_kpc=radii[0], direction=direction))
        else:
            spans.append(dict(direction=direction, sampled_radii_proper_kpc=radii))
    outer = spans[-1]["sampled_radii_proper_kpc"][-1] if spans else None
    return dict(samples=samples, intervals=spans, isolated_samples=isolated,
                outermost_interval_sample_proper_kpc=outer)


def measure_branch(path, model, states):
    """Measure the gas-peak frames with the same resolved-streaming criterion."""
    from g451_centre_rings import UnresolvedSpin, centred_profiles

    try:
        profiles = centred_profiles(path, model, states)
    except UnresolvedSpin as error:
        return dict(status="unresolved_spin", reason=str(error), intervals={})
    intervals = {name: streaming_intervals(row["rings"]) for name, row in profiles["profiles"].items()}
    return dict(status="measured", intervals=intervals, **profiles)


def interval_pairs(intervals):
    """Return neighbouring radii from resolved, same-sense intervals."""
    return {pair for span in intervals for pair in pairwise(span["sampled_radii_proper_kpc"])}


def common_tagged_intervals(branches):
    if set(branches) != {"l", "q"}:
        raise ValueError("Expected both G451 gravity models")
    # Azimuthal axes are independent between models. Compare their radial support.
    covered = []
    for gas in branches.values():
        if gas["status"] != "measured":
            return None
        tag = gas["intervals"][gas["selections"]["tag"]]
        covered.append(interval_pairs(tag["intervals"]))
    return sorted(covered[0] & covered[1])


def rotation_candidates(report):
    """Check for adjacent resolved annuli in each stellar frame."""
    radii = report["proper_radii_kpc"]
    common = {row["radius_kpc"] for row in report["common_streaming_rings"]}
    support = report.get("native_streaming_radii_kpc", {model: common for model in "lq"})
    if set(support) != {"l", "q"} or not all(set(rows) <= set(radii) for rows in (*support.values(), common)):
        raise ValueError("RAR radii differ from the paired sampling")
    intervals = {}
    for model in "lq":
        velocity = {r["radius_kpc"]: r["vphi_kms"] for r in report["models"][model]["rings"]}
        eligible = set(support[model])
        intervals[model] = [[a, b] for a, b in pairwise(radii)
                            if {a, b} <= eligible and velocity[a] * velocity[b] > 0]
    shared_intervals = [span for span in intervals["l"] if span in intervals["q"]]
    return dict(common_radii_proper_kpc=sorted(common), candidate_intervals_proper_kpc=shared_intervals,
                candidate_intervals_by_model_proper_kpc=intervals)


def stellar_resolution(report, resolved):
    """Check G451's particle-count bound at the same stellar centre as the RAR."""
    epoch = report["aexp"]
    if (resolved["stage"] != report["stage"] or not resolved["verified_rar_report"]
            or not math.isclose(resolved["z"], 1 / epoch - 1, rel_tol=1.e-11, abs_tol=1.e-11)):
        raise ValueError("resolution epoch or RAR link")
    for model in ("l", "q"):
        row = resolved["models"][model]
        if (row["stellar_association"] != report["models"][model]["selected"]
                or not math.isclose(row["aexp"], epoch, rel_tol=1.e-11)):
            raise ValueError("resolution measured another stellar centre")
    radius = resolved["models"]["l"]["overdensity_at_stellar_centre"]
    target = 1_000_000
    low, high = radius["fine_cdm_count_bounds"]
    if (radius["centre_box"] != report["models"]["l"]["selected"]["centre_box"]
            or radius["finest_cdm_target"] != target or not 0 <= low <= high):
        raise ValueError("invalid finest CDM count at the selected centre")
    return dict(count_bounds=[low, high], target=target,
                meets_target=radius["status"] == "radius_bracketed" and low >= target)


def stellar_frame_readiness(report, resolution):
    """Apply the same comparison criteria to the two resolution sequences."""
    result = dict(stage=report["stage"], aexp=report["aexp"], lcdm_resolution=None, decision="continue_hydro",
                  **rotation_candidates(report))
    if all(result["candidate_intervals_by_model_proper_kpc"].values()):
        verdict = stellar_resolution(report, resolution)
        result["lcdm_resolution"] = verdict
        if verdict["meets_target"]:
            result["decision"] = "compare_stellar_frame_curves"
    return result


def summarize(report, measurements, stage):
    model_names = {"l", "q"}
    if (report["stage"] != stage or report["scope"] != "pair"
            or set(report["models"]) != model_names
            or set(measurements["centre_rings"]) != model_names):
        raise ValueError("Expected the matching two-model G451 report")

    models = {}
    common_radii = None
    for model in ("l", "q"):
        state = report["models"][model]
        gas = measurements["centre_rings"][model]
        profiles = {}
        for name, profile in gas["profiles"].items():
            result = streaming_intervals(profile["rings"])
            radii = [sample["radius_proper_kpc"] for sample in result["samples"]]
            if not radii or (common_radii is not None and common_radii != radii):
                raise ValueError("The gas frames must use the same sampled radii")
            common_radii = radii
            profiles[name] = dict(centre_box=profile["xyz_box"],
                                  specific_gas_angular_momentum_kpc_kms=profile["j_kpc_kms"], **result)
        if ("tag" not in gas["selections"]
                or set(gas["selections"].values()) != set(profiles)):
            raise ValueError("Invalid gas-peak frame aliases")
        models[model] = dict(active_star_records=state["active_stars"],
                             cumulative_stellar_births=state["births"], sinks=state["sinks"],
                             elapsed_myr=state["Myr_since_z99"], frames=gas["selections"],
                             profiles=profiles)
    return dict(stage=stage, z=report["z"], radii_proper_kpc=common_radii, models=models,
                scope="Instantaneous density-weighted gas velocities in each gas-peak angular-momentum frame.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("stage")
    args = parser.parse_args()
    report = json.loads((args.source / "report.json").read_text())
    measurements = json.loads((args.source / "measurements.json").read_text())
    print(json.dumps(summarize(report, measurements, args.stage), allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
