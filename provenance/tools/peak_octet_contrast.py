"""Compare the model separation and the observed zoom dependence in each spatial octet."""
import io
import json
import os
from contextlib import redirect_stdout
from pathlib import Path
import runpy
import sys

import numpy as np


def amplitude(v):
    return np.sqrt(np.mean(np.sum(v*v, axis=-1), axis=1))


def describe(values):
    if not len(values):
        return None
    return dict(zip(("median", "p90", "p99", "maximum"),
                    np.quantile(values, [0.5, 0.9, 0.99, 1]).tolist()))


def compare(old_a, old_b, new_a, new_b):
    original = old_a - old_b
    enlarged = new_a - new_b
    weaker = np.minimum(amplitude(original), amplitude(enlarged))
    changed = amplitude(enlarged - original)
    bound = amplitude(new_a - old_a) + amplitude(new_b - old_b)
    assert np.all(changed <= bound * (1 + 1e-12) + 1e-27)
    use = weaker > 0
    return dict(octets=len(use), zero_separation=int((~use).sum()),
                drift_over_separation=describe(changed[use]/weaker[use]),
                summed_drifts_over_separation=describe(bound[use]/weaker[use]),
                summed_drifts_below_tenth=int(np.sum(bound < .1*weaker)),
                summed_drifts_below_separation=int(np.sum(bound < weaker)),
                same_signed_direction=int(np.sum(np.sum(original*enlarged, axis=(1, 2)) > 0)))


def main(source):
    source = source.resolve()
    os.chdir(source)
    sys.path.insert(0, str(source))
    printed = io.StringIO()
    with redirect_stdout(printed):
        data = runpy.run_path("task.py")
    assert json.loads(printed.getvalue()) == json.loads(Path("summary.json").read_text())
    old, new, take = data["old"], data["new"], data["take"]
    fields = []
    for dataset, indices in ((old, slice(None)), (new, take)):
        fields.append({m: dataset["internal"](dataset["forces"][m][indices]) for m in "qnl"})
    report = {}
    for name, selected in data["regions"].items():
        left, right = [{m: f[selected] for m, f in group.items()} for group in fields]
        count = int(np.count_nonzero(selected))
        assert count == data["regions"][name].sum() and count > 0
        ratios = []
        for group in (left, right):
            n = amplitude(group["n"])
            assert np.all(n > 0)
            ratios.append(amplitude(group["q"])/n)
        report[name] = dict(octets=count, q_stronger_in_both=int(np.sum(np.minimum(*ratios)>1)),
                            old_q_over_n=describe(ratios[0]), new_q_over_n=describe(ratios[1]),
                            pairs={a+b: compare(left[a], left[b], right[a], right[b])
                                   for a, b in (("q","n"), ("q","l"), ("n","l"))})
    assert sum(report[name]["octets"] for name in ("edge","near","middle","interior")) == report["all"]["octets"]
    return report


if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1])), indent=2, allow_nan=False))
