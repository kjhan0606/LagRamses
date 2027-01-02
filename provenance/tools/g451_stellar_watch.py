"""Follow verified outputs of the original G451 zooms without steering the integrator."""

from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys

import h5py

from g451_first_rar_observer import job_id, parse_manifest, receipt, require_parent
from g451_l13_history import EPOCHS, LATE_PREDECESSORS, LATE_SUCCESSORS, axis_depends_on_one_star
from g451_rotation_extent import rotation_candidates, stellar_resolution, streaming_intervals
from g451_z29_rotation import next_pair
from g451_z29_transfer import EXPANDED, BRIDGE, bridge_pair, check_transfer
from peak_qpp_p3_epoch import particle_inventory


PIN = "e7331a8325078fe6eef3141507d146ec789888ad"
REPLAY = "fde0fee293469be4982a24d99b1214a50b88779d"
START = {"z39": ("1923299", "1913267", "1910324"),
         "step621": ("1890162", "1804836", "1804835")}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def successor(stage, owner, writers, plan, jobs, children, *, pin=PIN):
    """Require an actual pair reservation in the hydro controller's receipt."""
    check((pin in (PIN, EXPANDED) or (pin == BRIDGE and stage not in ("z39","z29"))) and (stage != "z39" or pin == PIN), "wrong continuation revision")
    target = LATE_SUCCESSORS[stage]
    check(plan["analysis_execution"] == "paired_epoch_chain" and
          plan["source_z"] == int(stage[1:]) and plan["mode"] == "--same-"+stage and
          plan["paired_analysis"] == owner and plan["parents"] == writers, "wrong controller")
    left, right, pair = (job_id(jobs[k]) for k in ("l", "q", "pair"))
    check(len({owner, *writers.values(), left, right, pair}) == 6, "repeated child ID")
    check(all(math.isclose(plan["models"][m]["policy"]["scheduled_aout"], EPOCHS[target],
                           rel_tol=1.e-12) for m in "lq"), "wrong target epoch")
    if stage == "z39":
        check(next_pair(plan, jobs, children, owner, PIN) == pair, "unverified advance")
    else:
        for role in ("l", "q", "pair"):
            row, = [r for r in children if r["role"] == role]
            check(row["id"] == jobs[role], "job list mismatch")
        args = next(r["argv"] for r in children if r["role"] == "pair")
        tail = [pin, target, owner, pin, left, right, writers["l"], writers["q"],
                f'{plan["models"]["q"]["policy"]["input_number"]:05d}']
        deps = [a for a in args if a.startswith("--dependency=")]
        check(Path(args[-10]).name == "g451_epoch_chain.sbatch" and args[-9:] == tail and
              deps == [f"--dependency=afterok:{owner}:{left}:{right}"], "wrong pair dependency")
    return dict(stage=target, pair=pair, l=left, q=right)


def route(base, stage, pair, writers, evidence, pin):
    if stage == "step621":
        return None
    marker, product = receipt(base/"analysis"/f"g451_forward_{pair}", evidence)
    check(product("revision.txt").strip() == pin, "controller revision changed")
    if marker != "G451_FORWARD_SUBMITTED":
        review = json.loads(product("rotation_review.json"))
        check(review["stage"] == stage and review["paired_analysis"] == pair, "wrong review")
        check((marker == "G451_FORWARD_ROTATION_REVIEW" and stage != "z0" and
               review["decision"] == "compare_stellar_frame_curves") or
              (marker == "G451_FORWARD_PRESENT_REVIEW" and stage == "z0"), "invalid terminal state")
        return None
    check(stage in LATE_SUCCESSORS, "no successor at the present")
    return successor(stage, pair, writers, json.loads(product("plan.json")),
                     json.loads(product("jobs.json")),
                     [json.loads(s) for s in product("children.jsonl").splitlines()], pin=pin)


def audit_writer(path, model, epoch, summary, hashes):
    """Check the pinned input and count particle types directly in each HDF5 file."""
    source = path.parents[1]
    info = path.with_name("info_"+path.stem[-5:]+".txt")
    stamp = path.stat()
    for item in (path, info):
        check(item.resolve(strict=True) == item, "unexpected snapshot link")
        with item.open("rb") as stream:
            check(hashlib.file_digest(stream, "sha256").hexdigest() == hashes[str(item.relative_to(source))],
                  "changed checkpoint")
    with h5py.File(path, "r") as h:
        head = h["header"].attrs
        check(int(head["nstep_coarse"].item()) == summary["step"] and
              math.isclose(head["aexp"].item(), epoch, rel_tol=1.e-11), "epoch or step mismatch")
        active = head["qumond_force_enabled"].item() if "qumond_force_enabled" in head else 0
        check(active == int(model == "q"), "wrong gravity")
        actual = particle_inventory(h)
        check(all(summary[k] == v for k, v in actual.items()), "particle census mismatch")
    end = path.stat()
    check((stamp.st_ino, stamp.st_size, stamp.st_mtime_ns) ==
          (end.st_ino, end.st_size, end.st_mtime_ns), "checkpoint changed during inspection")
    return actual


def audit(base, rev, stage, pair, left, right, preceding):
    evidence = {}
    writers = dict(l=job_id(left), q=job_id(right))
    pin = REPLAY if stage == "step621" else PIN
    if stage in START:
        check((pair, left, right) == START[stage] and preceding == "0", "wrong first pair")
    else:
        root = base/"analysis"/f"g451_stellar_watch_{job_id(preceding)}"
        _, get = receipt(root, evidence, "G451_STELLAR_WATCH_VERIFIED "+LATE_PREDECESSORS[stage])
        prior = json.loads(get("audit.json"))
        expected = prior["next"]
        if stage == "z29" and preceding == "1923742" and expected["pair"] != pair:
            replacement = check_transfer(base, evidence, preceding, os.environ["SLURM_JOB_ID"], rev, pair=pair)
            expected = dict(expected, pair=replacement)
            pin = EXPANDED
        elif stage == "z24" and preceding == "1924299" and expected["pair"] != pair:
            expected = bridge_pair(base, evidence, preceding, os.environ["SLURM_JOB_ID"], rev, pair)
            pin = BRIDGE
        else:
            check(get("revision.txt").strip() == rev, "wrong parent observer revision")
            pin = prior["pair_revision"]
            check(pin in (PIN, EXPANDED, BRIDGE), "unknown controller revision")
        check(LATE_SUCCESSORS[prior["stage"]] == stage and expected == dict(stage=stage, pair=pair, **writers),
              "wrong parent observer")
    source = base/"analysis"/f"g451_pair_update_{job_id(pair)}"
    _, product = receipt(source, evidence, "G451_PAIR_VERIFIED "+stage)
    check(product("revision.txt").strip() == pin, "wrong paired analysis")
    report = json.loads(product("report.json"))
    measures = json.loads(product("measurements.json"))
    sources = product("sources.sha256")
    phase, lpath, qpath = product("snapshots.txt").split()
    epoch = EPOCHS["z49" if stage == "step621" else stage]
    check(phase == report["stage"] == stage and report["scope"] == "pair", "wrong stage")
    data, gas = {}, {}
    for model, path in zip("lq", map(Path, (lpath, qpath)), strict=True):
        root = base/"runs"/f"g451_{stage}_{model}_{writers[model]}"
        check(path.parents[1] == root and re.fullmatch(r"output_(\d{5})/data_\1\.h5",
              str(path.relative_to(root))), "snapshot does not belong to writer")
        _, read = receipt(root, evidence, f"G451_{stage.upper()}_VERIFIED {model}")
        summary = json.loads(read("summary.json"))
        hashes = parse_manifest(read("checkpoint.sha256"))
        for name in ("COMPLETE", "artifacts.sha256", "summary.json", "checkpoint.sha256"):
            require_parent(sources, root/name, evidence)
        state = report["models"][model]
        check(summary["model"] == model and summary["cumulative_births"] == state["births"] and
              all(summary[k] == state[k] for k in ("step", "active_stars", "sinks")) and
              all(math.isclose(s["aexp"], epoch, rel_tol=1.e-11) for s in (state, summary)), "writer mismatch")
        frame = measures["centre_rings"][model]
        profile = frame["profiles"][frame["selections"]["tag"]]
        check(profile["xyz_box"] == state["peaks"]["tag"]["xyz_box"], "gas centre mismatch")
        spheres = measures["spheres"][model]
        check(math.isclose(spheres["epoch"], epoch, rel_tol=1.e-11), "wrong expansion epoch")
        gas[model] = (streaming_intervals(profile["rings"], hubble_kms_per_kpc=spheres["H_kms_per_kpc"])
                      if profile["rings"] else None)
        data[model] = (path, model, epoch, summary, hashes)
    follow = route(base, stage, pair, writers, evidence, pin)
    with ProcessPoolExecutor(2) as pool:
        tasks = {m: pool.submit(audit_writer, *data[m]) for m in "lq"}
        census = {m: tasks[m].result() for m in "lq"}
    return dict(stage=stage, pair=pair, writers=writers, pair_revision=pin, census=census, next=follow,
                triggered=any(r["active_stars"] for r in census.values()), gas_peak_motion=gas,
                snapshots=[lpath, qpath], evidence=evidence)


def rar_support(profile, contrasts, candidates):
    """Check declining-branch overlaps against each model's own usable radii."""
    check(profile["aexp"] == contrasts["aexp"] and
          contrasts["stars"] == {m: profile["models"][m]["stars"] for m in "lq"},
          "different RAR epoch or population")
    result = contrasts["equal_acceleration"]
    coverage = contrasts["outward_low_acceleration_coverage"]
    failed = contrasts["projection_status"] == "failed"
    check((result["status"] == "projection_failed") == failed == (coverage["projected"] is None),
          "inconsistent projection failure")
    if failed:
        result = result["intrinsic_only"]
    check(result["stage"] == profile["stage"], "different acceleration epoch")
    low = result["outward_low_acceleration"]
    native = low["native_intervals"]
    check(low["reference_gbar_m_s2"] == coverage["reference_gbar_m_s2"] and
          bool(native) == bool(coverage["native"]["bounds_m_s2"]), "inconsistent native coverage")
    for interval in native:
        lower, upper = interval["gbar_bounds_m_s2"]
        check(0 < lower < upper <= low["reference_gbar_m_s2"] and
              all(interval["segments_proper_kpc"][m] in candidates[m] for m in "lq"),
              "invalid acceleration interval or streaming radii")
    views = set()
    for interval in low["intervals"]:
        segment = {k: interval[k] for k in ("gbar_bounds_m_s2", "segments_proper_kpc")}
        check(contrasts["projection_status"] == "evaluated" and segment in native
              and interval["inclinations_deg"], "unmatched projected interval")
        views.update(interval["inclinations_deg"])
    check(views == set(low["common_projected_inclinations_deg"]) ==
          {v["inclination_deg"] for v in coverage["projected"] or [] if v["bounds_m_s2"]},
          "different projected inclination coverage")
    return bool(native), sorted(views)


def verdict(audit, profile=None, contrasts=None, resolution=None):
    """The legacy status concerns rotation at fixed radius. RAR support is independent."""
    summary = dict(stage=audit["stage"], triggered=audit["triggered"],
                   active_stars={m: r["active_stars"] for m, r in audit["census"].items()})
    check(audit["triggered"] == any(summary["active_stars"].values()), "inconsistent stellar census")
    if profile is None:
        check(not audit["triggered"], "missing stellar analysis")
        return dict(summary, status="no_stars", stellar_rotation=None, fixed_radius_status="no_stars",
                    native_rar_status="no_stars", projected_rar_status="no_stars")
    check(profile["stage"] == contrasts["stage"] == audit["stage"] and
          profile["proper_radii_kpc"] == [.25, .5, 1., 2., 4., 8., 12., 16., 20.87], "wrong RAR epoch or grid")
    for m, path in zip("lq", audit["snapshots"], strict=True):
        row = profile["models"][m]
        check(row["snapshot"] == path and row["stars"] <= summary["active_stars"][m], "wrong stellar sample")
        admissible = [r["radius_kpc"] for r in row["rings"] if not r["flags"]]
        check(admissible == profile["native_streaming_radii_kpc"][m], "masked ring admitted")
        if row["rings"]:
            check([r["radius_kpc"] for r in row["rings"]] == profile["proper_radii_kpc"], "incomplete rings")
            for ring, aperture in zip(row["rings"], row["particle_profile"]["apertures"], strict=True):
                check(ring["radius_kpc"] == aperture["radius_kpc"] and
                      bool(aperture["coarse_cdm_count"]) == ("enclosed_coarse_cdm" in ring["flags"]),
                      "missing contamination flag")
    candidates = rotation_candidates(profile)
    summary.update(stellar_rotation=profile["stellar_frame_gas_rotation"], **candidates,
                   projection=contrasts["projection_status"],
                   coverage=contrasts["outward_low_acceleration_coverage"])
    intervals = candidates["candidate_intervals_by_model_proper_kpc"]
    native, views = rar_support(profile, contrasts, intervals)
    if not audit["triggered"]:
        return dict(summary, status="no_stars", fixed_radius_status="no_stars",
                    native_rar_status="no_stars", projected_rar_status="no_stars")
    shared = bool(candidates["candidate_intervals_proper_kpc"])
    eligible = "candidate"
    if shared or native:
        quality = stellar_resolution(profile, resolution)
        unstable = []
        for m, row in profile["models"].items():
            chosen, group = row["selected"], row["group"]
            check(all(chosen[k] == group[k] for k in ("first_star_id", "stars", "centre_box", "stellar_mass_msun")),
                  "different stellar group")
            if axis_depends_on_one_star(group["stars"], group["kinematics"]["leave_one_out_spin"]):
                unstable.append(m)
        summary.update(lcdm_resolution=quality, single_star_dependent_models=unstable)
        if not quality["meets_target"] or unstable:
            eligible = "insufficient_resolution_or_spin"
    rotation = eligible if shared else "no_common_rotation_interval"
    absent = ("no_shared_low_acceleration" if all(intervals.values()) else "no_paired_streaming_interval")
    intrinsic = eligible if native else absent
    projected = intrinsic
    if summary["projection"] == "failed":
        projected = "projection_failed"
    elif native and not views:
        projected = "no_shared_projected_inclination"
    return dict(summary, status=rotation, fixed_radius_status=rotation,
                native_rar_status=intrinsic, projected_rar_status=projected,
                rar_inclinations_deg=views)


def review_inputs(directory, watch):
    """Return verified verdict inputs and a reader for the same RAR receipt."""
    evidence = {}
    marker, get = receipt(directory/f"g451_stellar_watch_{job_id(watch)}", evidence)
    record = json.loads(get("audit.json"))
    stage = record["stage"]
    rev, phase, pair, left, right, _ = get("request.txt").split()
    check(marker == "G451_STELLAR_WATCH_VERIFIED " + stage and
          (rev, phase, pair, left, right) == (get("revision.txt").strip(), stage, record["pair"],
                                             record["writers"]["l"], record["writers"]["q"]),
          "different watcher registration")
    manifest = get("products.sha256")
    if not record["triggered"] and stage != "step621":
        check(not manifest.strip(), "unexpected stellar products")
        return (record,), None

    def verified(name, expected):
        path = directory/f"g451_{name}_{watch}"
        _, read = receipt(path, evidence, expected + " " + stage)
        for file in ("COMPLETE", "artifacts.sha256"):
            require_parent(manifest, path/file, evidence)
        check(read("revision.txt").strip() == rev, "different stellar analysis revision")
        return read

    rar = verified("rar_epoch", "G451_RAR_EPOCH_VERIFIED")
    resolution = verified("resolution", "G451_RESOLUTION_VERIFIED")
    check(rar("pair.json") == resolution("stellar_rar.json"), "different resolution profile")
    return (record, json.loads(rar("pair.json")), json.loads(rar("epoch_contrasts.json")),
            json.loads(resolution("resolution.json"))), rar


def review(directory, watch):
    """Reassess a completed observer from its small files, including pinned older runs."""
    inputs, _ = review_inputs(directory, watch)
    return verdict(*inputs)


if __name__ == "__main__":
    command, *args = sys.argv[1:]
    if command == "fields":
        data = json.loads(Path("audit.json").read_text())
        n = data["next"]
        print(int(data["triggered"]), data["pair_revision"], *(n[k] for k in ("stage", "pair", "l", "q"))
              if n else ("end", "0", "0", "0"))
        sys.exit()
    if command == "audit":
        result = audit(Path(args[0]), *args[1:])
    elif command == "review":
        root, watch = args
        result = review(Path(root), watch)
    elif command == "summary":
        result = verdict(*(json.loads(Path(p).read_text()) for p in args))
    else:
        raise ValueError("unknown operation")
    print(json.dumps(result, indent=2, allow_nan=False))
