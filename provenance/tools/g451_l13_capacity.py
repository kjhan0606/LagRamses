"""Derive a fixed-capacity G451 L13 retry from an archived refinement failure."""
import copy
import json
import math
from pathlib import Path
import re
import sys

from g451_first_audit import check_reader_memory
from g451_l13_continue import L13

BLOCK = 64
FIXED = re.compile(
    r"\[RESIZABLE\] GRID_CAPACITY_FIXED rank=(\d+) context=refine_fine required=(\d+) capacity=(\d+)"
)


def round_block(value):
    return math.ceil(value / BLOCK) * BLOCK


def recover(capacity, records, stage, failed_job):
    if (capacity["target"] != "g451" or capacity["initial_ic_levels"] != [8, 13]
            or "fixed_capacity_recovery" in capacity):
        raise ValueError("Expected the original paired G451 L13 stage")
    prev = capacity["reader_capacity"]
    lcdm_ranks = L13["l"][0]
    floor = round_block(prev["l"]["ngridtot"] // lcdm_ranks)
    if (not records or len({rank for rank, _, _ in records}) != len(records)
            or any(old != floor or required <= old or not 1 <= rank <= lcdm_ranks
                   for rank, required, old in records)):
        raise ValueError("Inconsistent AMR capacity failure records")
    largest = max(required for _, required, _ in records)
    lcdm_grid = round_block(1.25 * largest)
    grid_total = lcdm_ranks * lcdm_grid
    result = copy.deepcopy(capacity)
    result["reader_capacity"]["l"] = dict(ngridtot=grid_total, nparttot=8 * grid_total)
    result["reader_capacity"]["q"]["ngridtot"] = grid_total
    recovery = dict(original_stage=stage, failed_job=failed_job, previous_reader_capacity=prev,
                    failed_rank_grid_limit=floor, observed_rank_grid_requests=sorted(records),
                    largest_observed_grid_request=largest, rank_gib={})
    result["fixed_capacity_recovery"] = recovery
    estimates = {}
    for model, (ranks, baseline_gib) in L13.items():
        upper = check_reader_memory(result, model, ranks, 31 * 1024)
        gib_per_rank = max(baseline_gib, math.ceil(upper["minimum_gib_with_headroom"] / ranks))
        recovery["rank_gib"][model] = gib_per_rank
        estimates[model] = check_reader_memory(result, model, ranks, gib_per_rank * 1024)
    return result, estimates


def adapt_namelist(text, old, new):
    for key in ("ngridtot", "nparttot"):
        pattern = rf"(?m)^([ \t]*{key}[ \t]*=[ \t]*){old[key]}([ \t]*)$"
        text, count = re.subn(pattern, rf"\g<1>{new[key]}\g<2>", text)
        if count != 1:
            raise ValueError(f"Unexpected original {key}")
    return text


def main(original, failed, stage, job):
    source = Path(original)
    failed_run = Path(failed)
    records = [tuple(map(int, match.groups()))
               for log in failed_run.glob("rank_*.log")
               for match in FIXED.finditer(log.read_text())]
    original_capacity = json.loads((source / "capacity.json").read_text())
    capacity, estimates = recover(original_capacity, records, stage, job)
    Path("capacity.json").write_text(json.dumps(capacity, indent=2, allow_nan=False) + "\n")
    Path("memory.json").write_text(json.dumps(estimates, indent=2, allow_nan=False) + "\n")
    for model, name in (("l", "lcdm.nml"), ("q", "qumond.nml")):
        member = Path(model)
        member.mkdir()
        for level in range(8, 14):
            ic = f"ic{level}"
            (member / ic).symlink_to(source / model / ic, target_is_directory=True)
        deck = adapt_namelist((source / name).read_text(), original_capacity["reader_capacity"][model],
                              capacity["reader_capacity"][model])
        Path(name).write_text(deck)
        (member / "effective.nml").write_text(deck)
    print(json.dumps(dict(capacity=capacity, memory=estimates), indent=2, allow_nan=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
