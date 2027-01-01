"""How do stars born below the L12 mass floor affect a G451 L13 rotation curve?"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from g451_birth_mass import measure as donors
from g451_feedback_replay import compare, fingerprint, identity, verify
from g451_first_rar_observer import job_id, parse_manifest, receipt, require_parent
from g451_l13_history import EPOCHS, at_epoch, history
from g451_population import require, snapshot
from g451_rotation_extent import streaming_intervals
from rar_zoom_ring_forces import measure as sample_rings
from zoom_stellar_groups import measure as catalogue, stellar_kinematics


def restricted_frame(group, ids, position, mass, velocity, box, records, stars):
    """Keep the original association. Only the stars defining the frame change."""
    order = np.searchsorted(stars["id"], ids)
    require(len(ids) == group["stars"] and np.all(np.diff(ids) > 0)
            and np.all(order < len(stars)) and np.array_equal(stars["id"][order], ids)
            and set(ids) == records.keys(), "incomplete association birth history")
    rows = [records[i] for i in ids]
    np.testing.assert_array_equal([row[1] for row in rows], stars["proper"][order])
    initial = stars["initial"][order]
    np.testing.assert_allclose([row[2] for row in rows], initial, rtol=2.e-7, atol=0.)
    omit = np.array([row[-1] for row in rows], dtype=bool)
    keep = ~omit
    result = dict(first_star_id=group["first_star_id"], stars=len(ids), remaining=int(keep.sum()),
                  fraction_omitted_at_birth=float(initial[omit].sum()/initial.sum()),
                  fraction_omitted_now=float(mass[omit].sum()/mass.sum()),
                  centre_box=None, bulk_velocity_kms=None, spin_axis=None,
                  centre_shift_kpc=None, bulk_shift_kms=None, axis_change_deg=None)
    if not keep.any():
        return dict(result, status="empty")
    centre = np.asarray(group["centre_box"])
    baseline = group["kinematics"]
    if omit.any():
        delta = (position[keep] - centre + .5) % 1. - .5
        offset = np.average(delta, axis=0, weights=mass[keep])
        motion = stellar_kinematics((delta-offset)*box, velocity[keep], mass[keep])
    else:
        offset, motion = np.zeros(3), baseline
    result.update(centre_box=((centre+offset) % 1.).tolist(),
                  bulk_velocity_kms=motion["bulk_velocity_kms"], spin_axis=motion["spin_axis"],
                  centre_shift_kpc=float(box*np.linalg.norm(offset)),
                  bulk_shift_kms=float(np.linalg.norm(np.subtract(motion["bulk_velocity_kms"],
                                                                  baseline["bulk_velocity_kms"]))))
    if motion["spin_axis"] is None:
        return dict(result, status="undefined_spin")
    a, b = baseline["spin_axis"], motion["spin_axis"]
    angle = math.degrees(math.atan2(np.linalg.norm(np.cross(a, b)), np.dot(a, b)))
    return dict(result, status="shifted" if omit.any() else "unchanged", axis_change_deg=angle)


def rotation(path, frame, row):
    rings = row["rings"]
    radii = [r["radius_kpc"] for r in rings]
    if frame["spin_axis"] is None:
        return None
    if frame["status"] == "unchanged":
        resampled = rings
    else:
        native = sample_rings(path, radii, [0.], frame["centre_box"], frame["spin_axis"], 64,
                              ideal_gas_systemic_kms=frame["bulk_velocity_kms"])
        resampled = []
        for r in native["rings"]:
            gas = r["gas"]
            resampled.append(dict(radius_kpc=r["radius_physical_kpc"],
                                  largest_cell_proper_kpc=r["cell_width_physical_min_median_max_kpc"][-1],
                                  azimuths_in_center_leaf=r["azimuths_in_center_leaf"],
                                  vphi_kms=gas["mean_vphi_km_s"], sigma_phi_kms=math.sqrt(gas["variance_vphi_km2_s2"]),
                                  vr_mean_peculiar_kms=gas["mean_vr_km_s"], vr_rms_peculiar_kms=gas["rms_vr_km_s"],
                                  g_rot=r["gas_rotation_acceleration_m_s2"]))
        require([r["radius_kpc"] for r in resampled] == radii, "ring radii changed")

    def profile(data):
        return streaming_intervals([
            dict(r_kpc=r["radius_kpc"], max_cell_kpc=r["largest_cell_proper_kpc"],
                 centre_hits=r["azimuths_in_center_leaf"], vphi_kms=r["vphi_kms"],
                 sigma_phi_kms=r["sigma_phi_kms"], vr_kms=r["vr_mean_peculiar_kms"],
                 vr_rms_kms=r["vr_rms_peculiar_kms"]) for r in data],
            hubble_kms_per_kpc=row["hubble_kms_per_kpc"])

    before, after = profile(rings), profile(resampled)
    for left, right, x, y in zip(before["samples"], after["samples"], rings, resampled, strict=True):
        left["g_rot_m_s2"], right["g_rot_m_s2"] = x["g_rot"], y["g_rot"]
        right.update(delta_vphi_kms=y["vphi_kms"]-x["vphi_kms"],
                     delta_g_rot_m_s2=y["g_rot"]-x["g_rot"],
                     resolved_in_both=bool(left["direction"] and right["direction"]))
    return dict(original=before, restricted=after)


def collect(path, chain, model, parents, wanted, evidence, stamps):
    """Link accepted donors to the selected stars across all verified restart intervals."""
    selected = {}
    previous = None
    for index, (label, run) in enumerate(reversed(chain), start=1):
        _, product = receipt(run, evidence, f"G451_L13_{label.upper()}_VERIFIED {model}")
        require_parent(parents, run/"artifacts.sha256", evidence)
        policy = json.loads(product("policy.json")) if index > 1 else {}
        summary = json.loads(product("summary.json"))
        checkpoint = parse_manifest(product("checkpoint.sha256"))
        require(summary["model"] == model and policy.get("output_number", 1) == index
                and at_epoch(label, summary["aexp"], initial_level=13), "wrong writer or epoch")
        if previous is None:
            require(label == "epoch" and summary["cumulative_births"] == 0, "untracked early stars")
        else:
            inputs = product("inputs.sha256")
            require_parent(inputs, previous/"checkpoint.sha256", evidence)
            saved = json.loads(product("population.json"))
            audit = saved["population"]
            require(policy["parent"] == str(previous) and audit["new_stars"] ==
                    summary["cumulative_births"] - prior["cumulative_births"] >= 0,
                    "inconsistent birth counters")
            for state, record in ((prior, audit["before"]), (summary, audit["after"])):
                require(state["step"] == record["step"] and state["aexp"] == record["aexp"]
                        and policy["ranks"] == record["ranks"], "birth interval mismatch")
            if audit["new_stars"]:
                verify(run/"effective.nml", parse_manifest(inputs)["effective.nml"], evidence, stamps)
                logs = parse_manifest(product("logs.sha256"))
                require(set(logs) == {f"rank_{i}.log" for i in range(policy["ranks"])}, "missing rank")
                for name, digest in logs.items():
                    verify(run/name, digest, evidence, stamps)
                records, _ = donors(path, run, audit, saved["stellar_mass"], 13)
                for key in wanted.intersection(records):
                    require(key not in selected, "repeated birth across restarts")
                    selected[key] = records[key]
                del records
        previous, prior = run, summary
    for name in ("summary.json", "checkpoint.sha256"):
        require_parent(parents, run/name, evidence)
    number = f"{index:05d}"
    for entry in (path, path.parent/"COMPLETE", path.parent/f"header_{number}.txt",
                  path.parent/f"info_{number}.txt"):
        relative = str(entry.relative_to(run))
        require(relative in checkpoint, "incomplete final checkpoint")
        verify(entry, checkpoint[relative], evidence, stamps)
    return selected, policy, summary, audit["after"]


def evaluate(base, label, pair, model):
    require(label in EPOCHS and model in ("l", "q"), "invalid pair")
    base = base.resolve(strict=True)
    folder = base/"analysis"/f"g451_l13_{label}_pair_{job_id(pair)}"
    evidence, stamps = {}, {}
    _, product = receipt(folder, evidence, f"G451_L13_{label.upper()}_PAIR_VERIFIED")
    report = json.loads(product("stellar_rar.json"))
    row = report["models"][model]
    stage, left, right = product("snapshots.txt").split()
    path = Path(left if model == "l" else right)
    level, epoch, branch, writer = identity(path.parents[1].name)
    require((level, epoch, branch) == ("l13", label, model) and row["snapshot"] == str(path)
            and stage == report["stage"] == "l13-"+label, "different star and gas snapshots")
    number, chain = history(base/"runs", label, model, writer)
    require(number >= 2 and path == chain[0][1]/f"output_{number:05d}/data_{number:05d}.h5",
            "unexpected snapshot")
    require(at_epoch(label, report["aexp"], initial_level=13), "unexpected pair epoch")
    result = dict(stage=stage, model=model, pair=pair, snapshot=str(path), evidence=evidence,
                  scope="Fixed L13 galaxy and gas field. Omit frame stars whose birth cells could not "
                        "supply one L12 event. No relinking, dynamical evolution or new baryon solve.")
    if row["status"] != "stellar_frame":
        require(not row["rings"] and "selected" not in row, "unexpected unframed profile")
        return dict(result, status="no_reference_frame", reason=row["status"])
    group = row["group"]
    require(all(group[key] == row["selected"][key] for key in ("first_star_id", "centre_box", "stars"))
            and row["selected"]["g451_gas_aperture"]["mass_fraction"] > .5
            and row["radial_velocity_frame"] == "proper"
            and [r["radius_kpc"] for r in row["rings"]] == report["proper_radii_kpc"],
            "wrong stellar selection or rings")
    matches = []

    def visit(found, *arrays):
        if found["first_star_id"] == group["first_star_id"]:
            compare(group, found, "association")
            matches.append(arrays)

    initial = fingerprint(path)
    cat = catalogue(path, 1., 2, kinematics=True, visit=visit)
    members, = matches
    require(cat["positive_mass_stars"] == row["stars"]
            and math.isclose(cat["scale_factor"], report["aexp"], rel_tol=1.e-11),
            "changed stellar catalogue")
    records, policy, summary, expected = collect(path, chain, model, product("parents.sha256"),
                                                set(members[0]), evidence, stamps)
    require(initial == stamps[path], "changed during catalogue reconstruction")
    actual, stars = snapshot(path, policy["expected_cdm"], policy["ranks"], summary,
                             sink_capacity=policy["sink_capacity"])
    compare(expected, actual, "current population")
    frame = restricted_frame(group, *members, cat["physical_box_kpc"], records, stars)
    curves = rotation(path, frame, row)
    require(all(fingerprint(k) == v for k, v in stamps.items()), "input changed during analysis")
    return dict(result, status=frame["status"], frame=frame, gas=curves)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("epoch", choices=EPOCHS)
    parser.add_argument("pair")
    parser.add_argument("model", choices=("l", "q"))
    args = parser.parse_args()
    print(json.dumps(evaluate(args.base, args.epoch, args.pair, args.model), allow_nan=False, indent=2))
