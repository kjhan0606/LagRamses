"""Compare a second restart from each independently saved G451 capacity control."""
from pathlib import Path
import json
import math
import sys

import h5py
import numpy as np
from g451_original_capacity import events, compare_native_snapshots

ARMS = ("control", "expanded")
SINK = "RAR_NATIVE_SINK_ACCRETION_V1"


def event_comparison(left, right, model, start, end):
    """Preserve exact per-rank event order and separate work after the final dump."""
    if model not in ("l", "q") or not 0 <= start < end or not left or len(left) != len(right):
        raise ValueError("Invalid restart interval")
    windows = {}
    for name, tail in (("saved", False), ("after_output", True)):
        def select(rank):
            if any(not start <= int(row[0]) < end + (model == "l") for row in rank):
                raise ValueError("Accretion record outside the restart interval")
            return [row for row in rank if (int(row[0]) == end) == tail]
        a, b = [[select(rank) for rank in side] for side in (left, right)]
        mismatches, changed, worst = 0, set(), 0.
        aligned = True
        for x, y in zip(a, b, strict=True):
            if len(x) != len(y):
                aligned = False
                continue
            for source, target in zip(x, y, strict=True):
                if source == target:
                    continue
                mismatches += 1
                if len(source) != len(target) or source[:7] != target[:7]:
                    aligned = False
                    continue
                for column, (u, v) in enumerate(zip(source, target, strict=True), 1):
                    if u == v:
                        continue
                    changed.add(column)
                    f, g = float(u), float(v)
                    if not math.isfinite(f) or not math.isfinite(g):
                        raise ValueError("Nonfinite accretion value")
                    worst = max(worst, abs(f-g)/max(abs(f), abs(g), sys.float_info.min))
        windows[name] = dict(control=sum(map(len, a)), expanded=sum(map(len, b)),
                             exact=a == b, aligned=aligned, differing_rows=mismatches if aligned else None,
                             changed_columns=sorted(changed) if aligned else None,
                             max_symmetric_relative_difference=worst if aligned else None)
    if not windows["saved"]["control"] or not windows["saved"]["expanded"]:
        raise ValueError("Missing accretion in the saved interval")
    return windows


def checkpoint(model, number, ranks, target):
    files = [Path(model)/a/f"output_{number:05d}"/f"data_{number:05d}.h5" for a in ARMS]
    meta = []
    for file in files:
        with h5py.File(file) as f:
            header = f["header"].attrs
            part = f["particles"]
            counts = part["npart_per_cpu"][:]
            if (int(header["ncpu"].item()) != ranks or counts.shape != (ranks,)
                    or counts.sum() != part.attrs["npart_total"].item()
                    or not math.isclose(float(header["aexp"].item()), target, rel_tol=1.e-12)):
                raise ValueError("Mismatched MPI layout, population or time")
            meta.append(dict(stars=int(part.attrs["nstar_tot"].item()),
                             sinks=int(f["sinks"].attrs["nsink"].item()),
                             step=int(header["nstep_coarse"].item()), peak_particles=int(counts.max())))
            def finite(key, obj):
                if isinstance(obj, h5py.Dataset) and obj.dtype.kind == "f" and not np.isfinite(obj[()]).all():
                    raise ValueError("Nonfinite native field "+key)
            f.visititems(finite)
    if not all(d["stars"] and d["sinks"] for d in meta) or meta[0]["step"] != meta[1]["step"]:
        raise ValueError("Missing stars, sinks or common step")
    try:
        comparison = dict(exact=True, **compare_native_snapshots(files))
    except (ValueError, AssertionError) as error:
        comparison = dict(exact=False, first_mismatch=str(error)[:600])
    return dict(comparison, step=meta[0]["step"], layout=meta)


def compare(model, ranks, number, previous, target):
    parent = checkpoint(model, number, ranks, previous)
    child = checkpoint(model, number+1, ranks, target)
    left, right = [events(Path(model)/a, ranks) for a in ARMS]
    accretion = event_comparison(left[SINK], right[SINK], model, parent["step"], child["step"])
    other = {tag: dict(exact=left[tag] == right[tag], control=sum(map(len, left[tag])),
                       expanded=sum(map(len, right[tag]))) for tag in left if tag != SINK}
    return dict(parent=parent, child=child, accretion=accretion, other_events=other,
                full_equality=(parent["exact"] and child["exact"] and
                               all(s["exact"] for s in [*accretion.values(), *other.values()])))


if __name__ == "__main__":
    report = dict(l=compare("l", 16, 3, .027, .028), q=compare("q", 4, 2, .02024, .02036))
    print(json.dumps(report, indent=2, allow_nan=False))
