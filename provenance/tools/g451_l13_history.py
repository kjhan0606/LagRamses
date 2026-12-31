"""Bind G451 L13 restart records to the matched output sequence."""

import json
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


def history(runs, label, model, job):
    """Return the tip output number and its ancestry, newest first."""
    if model not in ("l", "q") or label not in EPOCHS:
        raise ValueError("Unexpected G451 L13 checkpoint type")
    paths = []
    output = expected = None
    while True:
        if not re.fullmatch(r"[1-9]\d*", str(job)):
            raise ValueError("Invalid G451 L13 checkpoint job ID")
        run = runs / f"g451_l13_{label}_{model}_{job}"
        paths.append((label, run))
        if label == "epoch":
            if expected not in (None, 1):
                raise ValueError("The L13 restart record names a different parent output")
            return 1 if output is None else output, paths

        plan = json.loads((run / "policy.json").read_text())
        number = plan["output_number"]
        if (type(number) is not int or not 2 <= number <= 5
                or plan.get("input_number", number - 1) != number - 1
                or expected is not None and number != expected):
            raise ValueError("The L13 restart record names a different parent output")
        if output is None:
            output = number
        expected = number - 1
        job = plan["parent_job"]
        parent = Path(plan["parent"])
        for candidate in PARENTS[label]:
            if parent == runs / f"g451_l13_{candidate}_{model}_{job}":
                label = candidate
                break
        else:
            raise ValueError("The L13 restart record names a different parent path")


if __name__ == "__main__":
    base, phase, branch, job_id = sys.argv[1:]
    number, path_history = history(Path(base), phase, branch, job_id)
    print(number)
    for epoch, directory in path_history:
        print(epoch, directory)
