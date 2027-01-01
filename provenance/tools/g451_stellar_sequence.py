"""Connect existing G451 rotation measurements across two adjacent production outputs."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import re
import sys

from g451_first_rar_observer import job_id, parse_manifest, read_small, receipt, require_parent
from g451_l13_history import EPOCHS, LATE_PREDECESSORS
from g451_population import require
from g451_rotation_extent import interval_pairs, stellar_streaming
from g451_stellar_history import catalogue, track


def histories(base, job, evidence):
    folder = base/"analysis"/f"g451_rar_epoch_{job_id(job)}"
    marker, product = receipt(folder, evidence)
    pair = json.loads(product("pair.json"))
    stage, left, right = product("snapshots.txt").split()
    require(stage in LATE_PREDECESSORS and marker == f"G451_RAR_EPOCH_VERIFIED {stage}"
            and pair["stage"] == stage and math.isclose(pair["aexp"], EPOCHS[stage], rel_tol=1.e-11),
            "not a verified late G451 pair")
    active = {}
    paths = dict(l=Path(left), q=Path(right))
    parents = product("parents.sha256")
    for model, p in paths.items():
        run = p.parents[1]
        require(run.parent == base/"runs" and p == p.resolve(strict=True)
                and re.fullmatch(fr"g451_{stage}_{model}_[1-9][0-9]*", run.name)
                and re.fullmatch(r"output_(\d{5})/data_\1\.h5", str(p.relative_to(run))),
                "unexpected production snapshot")
        require(pair["models"][model]["snapshot"] == str(p), "profile uses another snapshot")
        _, get = receipt(run, evidence, f"G451_{stage.upper()}_VERIFIED {model}")
        summary = json.loads(get("summary.json"))
        hashes = parse_manifest(get("checkpoint.sha256"))
        for name in ("checkpoint.sha256", "artifacts.sha256", "summary.json", "COMPLETE"):
            require_parent(parents, run/name, evidence)
        require(summary["model"] == model and math.isclose(summary["aexp"], pair["aexp"], rel_tol=1.e-11)
                and summary["active_stars"] >= pair["models"][model]["stars"], "wrong stellar census or epoch")
        active[model] = summary["active_stars"]
        for item in (p, p.with_name("info_"+p.stem[-5:]+".txt")):
            evidence[str(item)] = hashes[str(item.relative_to(run))]
    return dict(pair=pair, active=active, paths=paths, gas=stellar_streaming(pair)["models"])


def validate_restart(earlier, later, evidence):
    require(LATE_PREDECESSORS[later["pair"]["stage"]] == earlier["pair"]["stage"], "nonadjacent epochs")
    for model in "lq":
        first = earlier["paths"][model].parents[1]
        second = later["paths"][model].parents[1]
        records = read_small(second/"inputs.sha256", evidence,
                             parse_manifest(read_small(second/"artifacts.sha256", evidence)))
        for name in ("artifacts.sha256", "checkpoint.sha256"):
            require_parent(records, first/name, evidence)


def intervals(first, last, match, model):
    """List common physical samples only if both choices are uniquely reciprocal."""
    motion = [epoch["gas"][model]["rotation"] for epoch in (first, last)]
    report = dict(rotation_by_epoch=[m["intervals"] if m else None for m in motion],
                  common_proper_kpc=None)
    if match["status"] != "reciprocal":
        return report
    require(all(motion), "missing stellar gas table")
    both = sorted(set.intersection(*(interval_pairs(m["intervals"]) for m in motion)))
    # Keep separate signed speeds relative to each epoch's own stellar spin.
    rings = [{r["radius_kpc"]: r for r in epoch["pair"]["models"][model]["rings"]} for epoch in (first, last)]
    report["common_proper_kpc"] = both
    report["speeds"] = [dict(radius_proper_kpc=r, vphi_kms=[snap[r]["vphi_kms"] for snap in rings])
                        for r in sorted({r for edge in both for r in edge})]
    return report


def compare(first, last, model, evidence):
    epochs = []
    for current in (first, last):
        path = current["paths"][model]
        files = (path, path.with_name("info_"+path.stem[-5:]+".txt"))
        stamps = [item.stat() for item in files]
        for item in files:
            with item.open("rb") as stream:
                require(hashlib.file_digest(stream, "sha256").hexdigest() == evidence[str(item)], "bad checkpoint")
        sample = catalogue(path, model, current["pair"]["models"][model], active=current["active"][model])
        require(math.isclose(sample.a, current["pair"]["aexp"], rel_tol=1.e-11), "wrong catalogue epoch")
        require(all((stamp.st_ino, stamp.st_size, stamp.st_mtime_ns, stamp.st_ctime_ns)
                    == (now.st_ino, now.st_size, now.st_mtime_ns, now.st_ctime_ns)
                    for stamp, now in zip(stamps, (item.stat() for item in files))), "source changed")
        epochs.append(sample)
    match = track(*epochs)
    return dict(membership=match, **intervals(first, last, match, model))


def main(base, previous, current):
    evidence = {}
    first, last = (histories(base, job, evidence) for job in (previous, current))
    validate_restart(first, last, evidence)
    with ProcessPoolExecutor(2) as workers:
        futures = {m: workers.submit(compare, first, last, m, evidence) for m in "lq"}
        models = {m: f.result() for m, f in futures.items()}
    return dict(stages=[item["pair"]["stage"] for item in (first, last)], models=models, evidence=evidence,
                scope="Stellar identities link adjacent outputs within each zoom only. A link does not identify "
                      "a common progenitor across cosmologies or certify centrifugal balance.")


if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1]).resolve(strict=True), *sys.argv[2:]), indent=2, allow_nan=False))
