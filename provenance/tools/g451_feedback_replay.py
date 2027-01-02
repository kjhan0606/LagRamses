"""Recheck G451 stellar clocks across a completed restart without changing its receipts."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import h5py
import numpy as np

from ramses_snapshot_units import physical_units
from g451_birth_mass import measure as donor_measurement
from g451_first_rar_observer import parse_manifest, read_small, receipt, require_parent
from g451_l13_history import EPOCHS, LATE_PREDECESSORS, PARTIAL_OUTPUTS, at_epoch, checkpoint_parents
from g451_population import (DEFAULT_CAPTURE_LEDGER, DM, check_capture_mode, require, snapshot,
                             stellar_budget, transition)


RUN = re.compile(r"g451_(?:(l1[23])_)?([a-z0-9-]+)_([lq])_([1-9][0-9]*)")


def identity(name):
    match = RUN.fullmatch(name)
    require(match is not None, "expected a G451 writer basename")
    level, epoch, model, job = match.groups()
    require(epoch in EPOCHS or epoch in PARTIAL_OUTPUTS, "unknown G451 epoch")
    return level, epoch, model, job


def fingerprint(path):
    stat = path.stat()
    require(path.is_file() and path.resolve(strict=True) == path, f"invalid input {path}")
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def verify(path, expected, evidence, stamps):
    stamps[path] = fingerprint(path)
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    require(expected == digest, f"checksum mismatch for {path}")
    evidence[str(path)] = digest


def compare(old, new, prefix):
    """Check all previously reported fields, allowing new diagnostics."""
    for key, value in old.items():
        label = f"{prefix}.{key}"
        require(key in new, f"missing measurement {label}")
        if isinstance(value, dict):
            compare(value, new[key], label)
        else:
            require(new[key] == value, f"changed measurement {label}")


def clock(path, model):
    with h5py.File(path) as f:
        header = f["header"].attrs
        a, box, h0 = (header[key].item() for key in ("aexp", "boxlen_ini", "h0"))
        proper = header["qumond_proper_time"].item() if "qumond_proper_time" in header else None
        background = tuple(header[key].item() for key in ("omega_m", "omega_l", "omega_k", "h0"))
        require(np.asarray(header.get("qumond_force_enabled", 0)).item() == int(model == "q"), "wrong gravity flag")
    require(model != "q" or proper is not None, "missing QUMOND proper time")
    require(proper is None or math.isfinite(proper), "nonfinite proper time")
    units = physical_units(path, a, box, h0)
    return units.time_seconds / (a*a * 365.25 * 86400 * 1.e6), None if proper is None else float(proper), background


def expansion_interval(a0, a1, background):
    """Integrate H0 dt = da / (a E(a)) independently of the tabulated RAMSES clock."""
    matter, vacuum, curvature, h0 = background
    require(0 < a0 < a1 and h0 > 0 and math.isclose(matter+vacuum+curvature, 1., abs_tol=1.e-6),
            "invalid expansion history")
    x, w = np.polynomial.legendre.leggauss(32)
    a = a0 + .5*(x+1)*(a1-a0)
    e2 = matter/a**3 + curvature/a**2 + vacuum
    require(np.all(np.isfinite(e2) & (e2 > 0)), "invalid Hubble parameter")
    return float(.5*(a1-a0)*np.dot(w, 1./(a*np.sqrt(e2))))


def feedback(first, last, model, dm, ranks, capacity, audit):
    """Report committed source ages, separately from the age since birth."""
    scale, start, initial = clock(first, model)
    factor, end, final = clock(last, model)
    require(math.isclose(scale, factor, rel_tol=1.e-11), "changed physical clock scale")
    require(initial == final, "changed background cosmology")
    expected = factor * expansion_interval(audit["before"]["aexp"], audit["after"]["aexp"], final)
    result = dict(myr_per_unit=factor, proper_interval_myr=None, expansion_interval_myr=expected)
    if start is not None and end is not None:
        require(end > start, "non-increasing proper clock")
        result["proper_interval_myr"] = (end-start) * factor
        result["relative_clock_difference"] = result["proper_interval_myr"] / expected - 1.
    if not audit["after"]["inventory"]["active_stars"]:
        return result
    report, stars = snapshot(last, dm, ranks, sink_capacity=capacity)
    require(report == audit["after"], "changed stellar records")
    processed = stars["feedback_age"] * factor
    result.update(processed_age_range_myr=[float(processed.min()), float(processed.max())],
                  stars_with_unadvanced_clock=int(np.sum(processed == 0.)))
    if end is not None:
        actual = end-stars["proper"]
        result.update(stellar_age_range_myr=[float(actual.min()*factor), float(actual.max()*factor)],
                      maximum_unprocessed_age_myr=float((actual-stars["feedback_age"]).max()*factor))
    return result


def replay(base, parent, child):
    level, start, model, job = identity(parent)
    other, end, branch, next_job = identity(child)
    require((level, model) == (other, branch) and job != next_job, "different branch or repeated job")
    root = base.resolve(strict=True) / "runs"
    require(root.resolve(strict=True) == root, "invalid run root")
    evidence, stamps, standalone = {}, {}, []
    resolution = int(level[1:]) if level else 12

    def writer(name, epoch):
        folder = root / name
        marker = "G451_" + (level.upper() + "_" if level else "") + epoch.upper() + "_VERIFIED " + model
        _, product = receipt(folder, evidence, marker)
        summary = json.loads(product("summary.json"))
        policy = json.loads(product("policy.json"))
        number = policy.get("output_number", 1 if epoch == "epoch" else None)
        require(type(number) is int and 1 <= number <= 99999, "invalid output number")
        require(summary["model"] == model and policy.get("model", model) == model, "wrong model")
        require(at_epoch(epoch, summary["aexp"], initial_level=resolution, origin=policy.get("l12_origin")),
                "incorrect G451 epoch")
        checkpoint = parse_manifest(product("checkpoint.sha256"))
        artifacts = parse_manifest(read_small(folder / "artifacts.sha256", evidence))
        return folder, marker, product, summary, policy, number, checkpoint, artifacts

    previous = writer(parent, start)
    current = writer(child, end)
    prior, marker, _, before, old_policy, number, _, _ = previous
    run, _, product, after, policy, output, _, artifacts = current
    inputs = product("inputs.sha256")
    input_hashes = parse_manifest(inputs)
    verify(run / "effective.nml", input_hashes["effective.nml"], evidence, stamps)
    require_parent(inputs, prior / "checkpoint.sha256", evidence)
    if level:
        require(end != "epoch" and start in checkpoint_parents(end, resolution, origin=policy.get("l12_origin")),
                "unexpected resolution restart")
        require(policy["parent"] == str(prior) and str(policy["parent_job"]) == job
                and policy["parent_marker"] == marker, "wrong resolution parent")
        ranks, dm = policy["ranks"], policy["expected_cdm"]
        require(old_policy["ranks"] == ranks and old_policy.get("expected_cdm", dm) == dm,
                "changed resolution layout")
    else:
        require(LATE_PREDECESSORS.get(end) == start, "unexpected production restart")
        require_parent(inputs, prior / "artifacts.sha256", evidence)
        ranks, dm = policy["reader_ranks"], DM[model]
        require(old_policy["reader_ranks"] == policy["writer_ranks"] == ranks, "changed production ranks")
    require(type(ranks) is int and ranks > 0 and type(dm) is int and (dm > 0 if model == "l" else dm == 0),
            "invalid ranks or CDM inventory")
    require(number == policy["input_number"] == output - 1 and policy["start_step"] == before["step"]
            and policy["start_aexp"] == before["aexp"] and before["step"] < after["step"]
            and math.isclose(policy["scheduled_aout"], after["aexp"], rel_tol=1.e-11),
            "nonadjacent restart or incorrect clock")
    saved = json.loads(product("population.json"))
    reference = saved["population"] if level else saved
    require({"before", "after", "preserved_stars", "new_stars", "new_initial_mass",
             "old_stellar_mass_returned", "new_stellar_mass_returned", "new_sink_ids"} <= reference.keys(),
            "incomplete archived population")
    for side in ("before", "after"):
        require({"step", "aexp", "star_sha256", "inventory", "species", "sink_ids"} <= reference[side].keys(),
                "incomplete archived snapshot")

    def snapshot_path(record):
        folder, _, _, _, _, n, checkpoint, manifest = record
        prefix = f"output_{n:05d}/"
        for key in ("COMPLETE", f"info_{n:05d}.txt", f"header_{n:05d}.txt", f"data_{n:05d}.h5"):
            path = folder / (prefix + key)
            if key.startswith("header_") and prefix + key not in checkpoint:
                if str(path) in input_hashes:
                    verify(path, input_hashes[str(path)], evidence, stamps)
                    continue
                if prefix + key not in manifest:
                    # Some early writers only recorded this text header on disk.
                    stamps[path] = fingerprint(path)
                    read_small(path, evidence)
                    standalone.append(str(path))
                    continue
                expected = manifest[prefix + key]
            else:
                expected = checkpoint[prefix + key]
            verify(path, expected, evidence, stamps)
        return folder / (prefix + f"data_{n:05d}.h5")

    logs = parse_manifest(product("logs.sha256"))
    require(set(logs) == {f"rank_{i}.log" for i in range(ranks)}, "incomplete rank logs")
    for key, digest in logs.items():
        verify(run / key, digest, evidence, stamps)
    ledger = run / DEFAULT_CAPTURE_LEDGER
    if ledger.exists() or ledger.is_symlink() or ledger.name in artifacts:
        require(ledger.name in artifacts and (level or "sink_captures" in reference),
                "unverified capture ledger")
        verify(ledger, artifacts[ledger.name], evidence, stamps)
    # The writers occupy disjoint directories. Hash the two large files in parallel.
    with ThreadPoolExecutor(max_workers=2) as pool:
        first, last = pool.map(snapshot_path, (previous, current))
    early = level and not any(before[k] for k in ("active_stars", "cumulative_births", "sinks"))
    audit = transition(first, last, dm, ranks, run, before, after,
                       pre_stellar_writer=ranks if early else None,
                       parent_sink_capacity=old_policy.get("sink_capacity", 8),
                       sink_capacity=policy.get("sink_capacity", 8), capture_ledger=ledger)
    if not level:
        check_capture_mode(last, model, audit)
    if "sink_captures" in reference:
        require(reference["sink_captures"] == audit["sink_captures"], "changed sink capture history")
    compare(reference, audit, "population")
    budget = stellar_budget(last, audit)
    if level:
        compare(saved["stellar_mass"], budget, "stellar_mass")
    clocks = feedback(first, last, model, dm, ranks, policy.get("sink_capacity", 8), audit)
    _, donors = donor_measurement(last, run, audit, budget, resolution)
    for path, stamp in stamps.items():
        require(fingerprint(path) == stamp, f"changed input {path}")
    for name in set(evidence) - {str(p) for p in stamps}:
        read_small(Path(name), evidence)
    return dict(parent=parent, child=child, model=model, population=audit, stellar_mass=budget, feedback=clocks,
                stellar_donors=donors,
                status="stellar_clocks_checked" if after["active_stars"] else "no_stars",
                headers_without_archived_digest=standalone, evidence=evidence)


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("assertions must be enabled")
    base, parent, child = sys.argv[1:]
    print(json.dumps(replay(Path(base), parent, child), indent=2, allow_nan=False, sort_keys=True))
