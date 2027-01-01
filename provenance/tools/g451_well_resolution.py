"""Confinement at fixed G451 sites, with independent checks across time and resolution."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy import ndimage

from g451_gas_wells import N, RADII, catalogue, links
from g451_l13_history import EPOCHS, history
from g451_well_history import domain, load


SLOTS = ("l12", "l13", "q12", "q13")
WRITERS = dict(l12=1914121, l13=1915476, q12=1914122, q13=1915477)


def match(left, right, *, simultaneous=True):
    # Determine uniqueness before restricting to the common footprint.
    # Dropping a nearby competitor must not turn an ambiguity into a match.
    result = links(left, right, simultaneous=simultaneous)
    for key, data in (("first", left), ("second", right)):
        allowed = {tuple(p["cell_xyz"]) for p in data["peaks"] if p["on_common_footprint"]}
        for row in result["unique_pairs"]:
            row[key+"_covered"] = tuple(row[key]) in allowed
    result["common_pairs"] = [p for p in result["unique_pairs"] if p["first_covered"] and p["second_covered"]]
    result["eligible_for_persistence"] &= bool(result["common_pairs"])
    return result


def mapping(link):
    return {tuple(p["first"]): tuple(p["second"]) for p in link["common_pairs"]}


def closed_matches(first, second, low, high):
    """Both routes from the first coarse peak must lead to the same final fine peak."""
    early, late, lo, hi = map(mapping, (first, second, low, high))
    return [dict(first_low=x, first_high=y, second_low=lo[x], second_high=hi[y])
            for x, y in early.items() if x in lo and y in hi and late.get(lo[x]) == hi[y]]


def compare(phase, records, origin, common, trace):
    if set(records) != set(SLOTS) or phase not in ("epoch", "z71"):
        raise ValueError("Require both resolutions and models at a scheduled epoch")
    if common.shape != trace.shape or np.any(common & ~trace):
        raise ValueError("Invalid search footprint")
    for key, item in records.items():
        meta = item["meta"]
        if (meta["model"] != key[0] or not np.isclose(meta["aexp"], EPOCHS[phase], rtol=1.e-11, atol=0)
                or meta["synchronized"] != (key[0] == "q")):
            raise ValueError("Mismatched epoch, model or force timing")
        for row in item["peaks"]:
            index = np.asarray(row["cell_xyz"]) - origin
            if np.any(index < 0) or np.any(index >= trace.shape) or not trace[tuple(index)]:
                raise ValueError("Unregistered gas peak")
            row["on_common_footprint"] = bool(common[tuple(index)])
            if row["on_common_footprint"] and row["status"] == "insufficient_coverage":
                raise ValueError("Common search includes an incomplete aperture")
        valid = [row for row in item["peaks"] if row["on_common_footprint"]]
        item["common_counts"] = dict(peaks=len(valid), candidates=sum(r["status"] == "candidate" for r in valid))
    by_model = {m: match(records[m+"12"], records[m+"13"]) for m in "lq"}
    by_level = {j: match(records["l"+j], records["q"+j]) for j in ("12", "13")}
    return dict(phase=phase, traced_cells=int(trace.sum()), common_cells=int(common.sum()),
                coverage="empty" if not common.any() else "full" if np.array_equal(trace, common) else "partial",
                samples=records, by_model=by_model, by_level=by_level,
                four_way_sites=closed_matches(by_model["l"], by_model["q"], by_level["12"], by_level["13"]))


def persistence(previous, current):
    if (previous["phase"], current["phase"]) != ("epoch", "z71"):
        raise ValueError("Expected consecutive G451 science outputs")
    result = {}
    for model in "lq":
        tracks = [match(previous["samples"][model+j], current["samples"][model+j], simultaneous=False)
                  for j in ("12", "13")]
        sites = closed_matches(previous["by_model"][model], current["by_model"][model], *tracks)
        accepted = all(row["eligible_for_persistence"] for row in tracks)
        result[model] = dict(l12=tracks[0], l13=tracks[1], matched_sites=sites,
                             synchronized_candidates=sites if accepted else [])
    return result


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(base, phase, slot, report):
    model, level = slot[0], int(slot[1:])
    row = report["models"][model]
    i = level-12
    snapshot = Path(row["snapshots"][i])
    run = snapshot.parents[1]
    job = run.name.rsplit("_", 1)[-1]
    number, ancestors = history(base/"runs", phase, model, job, initial_level=level)
    expected = base/"runs"/f"g451_l{level}_{phase}_{model}_{job}"
    if (run != expected or ancestors[-1][1].name != f"g451_l{level}_epoch_{model}_{WRITERS[slot]}"
            or snapshot != run/f"output_{number:05d}"/f"data_{number:05d}.h5"
            or snapshot.resolve(strict=True) != snapshot or (run/"FAILED").exists()
            or (run/"COMPLETE").read_text().strip() != f"G451_L{level}_{phase.upper()}_VERIFIED {model}"):
        raise ValueError("Wrong checkpoint identity or lineage")
    for name in ("artifacts.sha256", "checkpoint.sha256"):
        if digest(run/name) != row["manifest_digests"][i][name]:
            raise ValueError("Manifest changed since the resolution comparison")
    # Restarts seal the namelist in inputs.sha256, in turn sealed by artifacts.sha256.
    required_meta = ["summary.json", "effective.nml"] if phase == "epoch" else [
        "summary.json", "policy.json", "inputs.sha256"]
    for name, required in (("artifacts.sha256", required_meta),
                           ("checkpoint.sha256", [f"output_{number:05d}/{stem}_{number:05d}.{ext}"
                                                  for stem, ext in (("data", "h5"), ("info", "txt"))])):
        listed = {line.split(maxsplit=1)[1] for line in (run/name).read_text().splitlines()}
        if not set(required).issubset(listed):
            raise ValueError("Missing data or metadata digest")
    subprocess.run(["sha256sum", "--strict", "--status", "-c", "artifacts.sha256", "checkpoint.sha256"],
                   cwd=run, check=True)
    if phase == "z71":
        deck = [line.split(maxsplit=1)[0] for line in (run/"inputs.sha256").read_text().splitlines()
                if line.split(maxsplit=1)[1] == "effective.nml"]
        if deck != [digest(run/"effective.nml")]:
            raise ValueError("Unverified restart namelist")
    return snapshot


def measure(base, phase, report, slot, origin, trace):
    path = verify(base, phase, slot, report)
    fields, meta = load(path, slot[0], origin, trace.shape)
    data = catalogue(fields, origin, trace, meta)
    complete = ndimage.minimum_filter(fields[..., 10] == 1, size=2*max(RADII)+1, mode="constant", cval=0)
    data["searchable_at_both_radii"] = int(np.count_nonzero(complete[trace]))
    return data, complete[trace]


def main(base, source, phase, prior=None):
    from concurrent.futures import ProcessPoolExecutor
    report = json.loads((source/"comparison.json").read_text())
    if report["mode"] != ("compare" if phase == "epoch" else "compare-z71"):
        raise ValueError("Require a real resolution comparison")
    cells = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
    if len(cells) != 2015:
        raise ValueError("Incomplete parent registration")
    origin, trace = domain(np.column_stack([cells[k] for k in ("ix", "iy", "iz")]).astype(int))
    common = trace.copy()
    records = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        tasks = {k: pool.submit(measure, base, phase, report, k, origin, trace) for k in SLOTS}
        for key, task in tasks.items():
            data, usable = task.result()
            records[key] = data
            common[trace] &= usable
            print(key, data["counts"], flush=True)
    result = compare(phase, records, origin, common, trace)
    if phase == "z71":
        result["persistence"] = persistence(json.loads((prior/"wells.json").read_text()), result)
    result["scope"] = ("Instantaneous gas confinement in two finite apertures. "
                       "LCDM uses provisional saved forces. No galaxy or rotation inference.")
    with Path("wells.json").open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4]) if len(sys.argv) == 5 else None)
