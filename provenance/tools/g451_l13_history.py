"""Bind the G451 restart records to the matched output sequence."""

import json
import math
from pathlib import Path
import re
import sys


EPOCHS = {
    "epoch": 0.011699877790578905,
    "z71": 0.01387312356273937,
    "z59": 0.016713407728917315,
    "z49": 0.020007157295233967,
    "z39": 1 / 40,
}
PARENTS = {
    "z71": ("epoch",),
    "z59": ("z71",),
    "z49": ("z71", "z59"),
    "z39": ("z49",),
}
LATE_EPOCHS = (39, 29, 24, 19, 14, 9, 7, 4, 3, 2, 1, 0)
L12_AFTER_Z29 = tuple(f"z{z}" for z in LATE_EPOCHS[2:])
LATE_SUCCESSORS = {f"z{source}": f"z{target}" for source, target in zip(LATE_EPOCHS, LATE_EPOCHS[1:])}
LATE_PREDECESSORS = {target: source for source, target in LATE_SUCCESSORS.items()}
EPOCHS.update({f"z{z}": 1 / (1 + z) for z in LATE_EPOCHS})
PARENTS.update({target: (source,) for target, source in LATE_PREDECESSORS.items()})
# The geometric midpoint halves the logarithmic expansion interval.
MIDPOINTS = {target: f"{target}-mid" for target in ("z39", *LATE_PREDECESSORS)}
for target, midpoint in MIDPOINTS.items():
    parent, = PARENTS[target]
    EPOCHS[midpoint] = math.sqrt(EPOCHS[parent] * EPOCHS[target])
    PARENTS[midpoint] = (parent,)
    PARENTS[target] = (parent, midpoint)

# Each of these science outputs can need several Slurm allocations.
PARTIAL_OUTPUTS = {f"{target}-part": target for target in ("z71", "z49", "z39", *LATE_PREDECESSORS)}
for partial, target in PARTIAL_OUTPUTS.items():
    PARENTS[partial] = (*PARENTS[target], partial)
    PARENTS[target] += (partial,)
MAX_OUTPUT_NUMBER = 99999  # RAMSES output names have five digits.


def axis_depends_on_one_star(stars, check):
    """A finite tilt measures sensitivity. Loss of the axis requires another epoch."""
    defined, lost = check["defined_axes"], check["undefined_axes"]
    tilt = check["maximum_axis_change_deg"]
    if (any(type(n) is not int or n < 0 for n in (stars, defined, lost))
            or stars < 2 or defined + lost != stars
            or (stars == 2 and defined != 0)
            or (defined == 0) != (tilt is None)
            or (tilt is not None and not 0 <= tilt <= 180)):
        raise ValueError("Inconsistent stellar spin omission counts or angles")
    return lost > 0


def projection_decision(report, phase):
    """Preserve the first curves and look for declining-branch low accelerations."""
    if report["stage"] != f"l13-{phase}" or report["status"] not in (
            "evaluated", "no_common_acceleration_interval", "no_common_stellar_streaming"):
        raise ValueError("Unexpected projected G451 acceleration report")
    inclinations = report["common_projected_inclinations_deg"]
    weak = report["outward_low_acceleration"]
    supported = weak["common_projected_inclinations_deg"]
    intervals = weak["intervals"]
    reference = weak["reference_gbar_m_s2"]
    if (not isinstance(inclinations, list) or not isinstance(supported, list)
            or (inclinations and report["status"] != "evaluated")
            or not math.isfinite(reference) or reference <= 0):
        raise ValueError("Invalid G451 acceleration coverage")
    recorded = set()
    for interval in intervals:
        lower, upper = interval["gbar_bounds_m_s2"]
        views = interval["inclinations_deg"]
        if not 0 < lower < upper <= reference or not views or not set(views).issubset(inclinations):
            raise ValueError("Inconsistent low-acceleration sightline support")
        recorded.update(views)
    if recorded != set(supported):
        raise ValueError("Missing low-acceleration interval evidence")
    if supported:
        return "outward_low_acceleration"
    return "common_rotation_only" if inclinations else "no_matched_projection"


def l12_origin_epoch(target, origin=None):
    """Validate the supplied source epoch of a matched L12 restart."""
    if target in ("z49", "z39", "z29"):
        expected = PARENTS[target][0]
        if origin is None or origin == expected:
            return expected
    elif target in L12_AFTER_Z29:
        origin = "z29" if origin is None else origin
        # The low-resolution pair adopts the common LLF transport at z39.
        if origin in ("z39", "z29", *L12_AFTER_Z29) and EPOCHS[origin] < EPOCHS[target]:
            return origin
    raise ValueError(f"Invalid L12 restart source {origin} for {target}")


def checkpoint_parents(label, initial_level, *, origin=None):
    target = PARTIAL_OUTPUTS.get(label, label)
    if initial_level == 12 and target in L12_AFTER_Z29:
        return l12_origin_epoch(target, origin), f"{target}-part"
    return PARENTS[label]


def at_epoch(label, scale_factor, *, initial_level=13, origin=None):
    if label in PARTIAL_OUTPUTS:
        target = PARTIAL_OUTPUTS[label]
        source = checkpoint_parents(target, initial_level, origin=origin)[0]
        return EPOCHS[source] < scale_factor < EPOCHS[target]
    return math.isclose(scale_factor, EPOCHS[label], rel_tol=1.e-11)


def link_restart_inputs(parent, destination, initial_level):
    """Point each new restart at the original IC and stellar input directories."""
    if initial_level not in (12, 13):
        raise ValueError("Unexpected G451 IC level")
    names = [f"ic{level}" for level in range(8, initial_level + 1)] + ["ssp"]
    sources = {}
    for name in names:
        previous, new = parent / name, destination / name
        source = previous.resolve(strict=True)
        if not source.is_dir() or not source.samefile(previous):
            raise ValueError(f"Invalid restart input directory {previous}")
        if new.is_symlink() or new.exists():
            raise FileExistsError(new)
        sources[name] = source
    for name, source in sources.items():
        new = destination / name
        new.symlink_to(source, target_is_directory=True)
        if not new.samefile(parent / name):
            raise ValueError(f"Changed restart input {name}")
    return {name: str(path) for name, path in sources.items()}


def history(runs, label, model, job, *, initial_level=13):
    """Return the tip output number and its ancestry, newest first."""
    if (initial_level not in (12, 13) or model not in ("l", "q")
            or (label not in EPOCHS and label not in PARTIAL_OUTPUTS)):
        raise ValueError("Unexpected G451 checkpoint type")
    paths = []
    output = expected = None
    while True:
        if not re.fullmatch(r"[1-9]\d*", str(job)):
            raise ValueError("Invalid G451 checkpoint job ID")
        run = runs / f"g451_l{initial_level}_{label}_{model}_{job}"
        paths.append((label, run))
        if label == "epoch":
            if expected not in (None, 1):
                raise ValueError("The G451 restart record names a different parent output")
            return 1 if output is None else output, paths

        plan = json.loads((run / "policy.json").read_text())
        number = plan["output_number"]
        if (type(number) is not int or not 2 <= number <= MAX_OUTPUT_NUMBER
                or plan.get("input_number", number - 1) != number - 1
                or expected is not None and number != expected):
            raise ValueError("The G451 restart record names a different parent output")
        if output is None:
            output = number
        expected = number - 1
        job = plan["parent_job"]
        parent = Path(plan["parent"])
        origin = plan.get("l12_origin")
        for candidate in checkpoint_parents(label, initial_level, origin=origin):
            if parent == runs / f"g451_l{initial_level}_{candidate}_{model}_{job}":
                if label in PARTIAL_OUTPUTS or candidate in PARTIAL_OUTPUTS:
                    start, end = plan["start_aexp"], plan["scheduled_aout"]
                    if (not at_epoch(candidate, start, initial_level=initial_level, origin=origin)
                            or not at_epoch(label, end, initial_level=initial_level, origin=origin)
                            or start >= end):
                        raise ValueError("The G451 continuation record has an invalid expansion interval")
                    if initial_level == 12 and candidate in PARTIAL_OUTPUTS:
                        target = PARTIAL_OUTPUTS[candidate]
                        if target in L12_AFTER_Z29:
                            prior = json.loads((parent / "policy.json").read_text()).get("l12_origin")
                            if l12_origin_epoch(target, prior) != l12_origin_epoch(target, origin):
                                raise ValueError("The G451 partial restart changed its L12 source epoch")
                label = candidate
                break
        else:
            raise ValueError("The G451 restart record names a different parent path")


if __name__ == "__main__":
    base, phase, branch, job_id, *level = sys.argv[1:]
    number, path_history = history(Path(base), phase, branch, job_id,
                                   initial_level=int(level[0]) if level else 13)
    print(number)
    for epoch, directory in path_history:
        print(epoch, directory)
