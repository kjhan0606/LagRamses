"""G451 gas kinematics at equal redshift and at nearby elapsed proper times."""
import json
import math
from pathlib import Path
import sys

from g451_rotation_extent import check_expansion, interval_pairs, summarize
from zoom_paired_ages import elapsed_myr, read_info


SITES = {"trace": 2015, "g451_2": 33, "g451_4": 257, "g451_8": 2109}
CENTRE = [126, 126, 127]
RADII = [.25, .5, 1., 2., 4., 8.]


def load(path):
    return json.loads(path.read_text())


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-12)


def fixed_region(fixed, model, state, hubble):
    """Use the original comoving cells. Never recenter these rates on a later peak."""
    if fixed["centres"]["g451"] != CENTRE:
        raise ValueError("Different G451 parent coordinates")
    row = fixed["expansion"].get(model)
    if row is None:
        if any(state.get(key) for key in ("active_stars", "births", "sinks")):
            return None
        raise ValueError("Missing pre-stellar flow data")
    if (not close(row["aexp"], state["aexp"]) or row["step"] != state["step"]
            or not close(row["H_kms_kpc"], hubble) or not close(row["cell_kpc"] * 256, state["box_kpc"])):
        raise ValueError("Fixed sites and tagged rings refer to different outputs")
    result = {}
    for site, cells in SITES.items():
        values = row["sites"][site]
        axes = values["principal_proper_over_H"]
        dilation = values["proper_over_H"]
        if (values["cells"] != cells or len(axes) != 3 or sorted(axes) != axes
                or not all(map(math.isfinite, [*axes, dilation]))
                or not axes[0]-1e-10 <= dilation <= axes[-1]+1e-10
                or not close(1 + values["peculiar_over_H"], dilation)):
            raise ValueError("Invalid fixed-region expansion")
        result[site] = dict(rms_growth_over_H=dilation, rms_growth_kms_per_kpc=dilation*hubble,
                            principal_growth_over_H=axes, cells=cells,
                            radius_proper_kpc=None if site == "trace" else int(site[-1])*row["cell_kpc"])
    return result


def tagged(profile):
    """Keep velocities in each peak's own gas frame and mask unresolved radii."""
    result = {}
    if [s["radius_proper_kpc"] for s in profile["samples"]] != RADII:
        raise ValueError("Unexpected G451 ring grid")
    for s in profile["samples"]:
        if {"centre_cell", "radial_resolution"}.intersection(s["flags"]):
            continue
        speed = abs(s["vphi_kms"])
        limit = max(s["vr_rms_kms"], s["sigma_phi_kms"])
        result[s["radius_proper_kpc"]] = dict(
            abs_vphi_kms=speed, radial_rms_proper_kms=s["vr_rms_kms"], sigma_phi_kms=s["sigma_phi_kms"],
            streaming_ratio=speed / limit if limit > 0 else None,
            radial_mean_over_HR=s["vr_mean_proper_kms"]/s["hubble_speed_kms"])
    return result


def read_epoch(folder, stage):
    report, data = (load(folder / name) for name in ("report.json", "measurements.json"))
    check_expansion(folder, stage, report, data)
    curves = summarize(report, data, stage)
    _, *paths = (folder / "snapshots.txt").read_text().split()
    result = {}
    for model, snapshot in zip("lq", map(Path, paths), strict=True):
        info = read_info(snapshot.with_name("info_" + snapshot.stem[-5:] + ".txt"))
        age = elapsed_myr(*(info[k] for k in ("aexp", "H0", "omega_m", "omega_l", "omega_k")))
        state = report["models"][model]
        branch = curves["models"][model]
        if not close(age, branch["elapsed_myr"]):
            raise ValueError("Elapsed time differs from the snapshot background")
        peak = branch["profiles"][branch["frames"]["tag"]]
        hubble = branch["hubble_kms_per_kpc"]
        result[model] = dict(stage=stage, model=model, aexp=state["aexp"], elapsed_myr=age,
                             hubble_kms_per_kpc=hubble, active_stars_box=state["active_stars"],
                             cumulative_births_box=state["births"], sinks_box=state["sinks"],
                             tagged_peak_box=peak["centre_box"], rings=tagged(peak),
                             streaming_intervals=peak["intervals"],
                             fixed=fixed_region(data["fixed_sites"], model, state, hubble))
    return result, curves


def contrast(values, reference):
    """Compare the two sampled endpoints and the equal-redshift control without interpolation."""
    if reference is None or any(v is None for v in values):
        return None
    early, late, same = [reference-v for v in values]
    return dict(earlier_q=early, later_q=late, same_z=same,
                sign_agrees_at_all_three_samples=(min(early, late, same) > 0 or max(early, late, same) < 0))


def compare(left, earlier, later, same):
    controls = [earlier, later, same]
    age = left["elapsed_myr"]
    if ([row["stage"] for row in [left, *controls]] != ["z39", "extend", "step621", "z39"]
            or left["model"] != "l" or any(q["model"] != "q" for q in controls)
            or not close(left["aexp"], same["aexp"])
            or not earlier["aexp"] < later["aexp"] < same["aexp"]
            or not 0 < earlier["elapsed_myr"] < age < later["elapsed_myr"] < same["elapsed_myr"]):
        raise ValueError("The QUMOND outputs do not bracket the LCDM elapsed time")
    profiles = [left, *controls]
    common = sorted(set.intersection(*(set(row["rings"]) for row in profiles)))
    rings = {}
    for r in common:
        rings[r] = {key: contrast([row["rings"][r][key] for row in controls], left["rings"][r][key])
                    for key in ("abs_vphi_kms", "radial_mean_over_HR", "streaming_ratio")}
    sites = None
    if all(row["fixed"] is not None for row in profiles):
        sites = {site: {key: contrast([row["fixed"][site][key] for row in controls],
                                      left["fixed"][site][key])
                        for key in ("rms_growth_over_H", "rms_growth_kms_per_kpc")} for site in SITES}
    pairs = {row["stage"]: sorted(interval_pairs(left["streaming_intervals"])
                                  & interval_pairs(row["streaming_intervals"])) for row in controls}
    differences = {row["stage"]: row["elapsed_myr"]-age for row in controls}
    closest = min(differences, key=lambda x: abs(differences[x]))
    return dict(q_minus_l_elapsed_myr=differences, closest_q_stage=closest,
                closest_abs_offset_over_l_elapsed=abs(differences[closest])/age,
                common_resolved_radii_proper_kpc=common, common_streaming_pairs_by_q_stage=pairs,
                fixed_region_l_minus_q=sites, tagged_peak_l_minus_q=rings,
                samples=dict(lcdm=left, q_earlier=earlier, q_later=later, q_same_z=same),
                scope="Time since z=99. Fixed volumes use comoving coordinates. Each gas peak defines its own "
                      "centre and axis. Endpoint comparisons impose no interpolation or continuity of rotation.")


def main(root, rotation, owner):
    if not owner.isdecimal() or int(owner) < 1:
        raise ValueError("Invalid paired analysis job")
    early, _ = read_epoch(root / "g451_pair_update_1899844", "extend")
    late, _ = read_epoch(root / "g451_pair_update_1890162", "step621")
    current, curves = read_epoch(root / f"g451_pair_update_{owner}", "z39")
    # Use the independently registered proper-velocity decision at the same redshift.
    if json.loads(json.dumps(curves, allow_nan=False)) != load(rotation):
        raise ValueError("Disagreement with the sealed G451 z=39 rotation report")
    result = compare(current["l"], early["q"], late["q"], current["q"])
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
