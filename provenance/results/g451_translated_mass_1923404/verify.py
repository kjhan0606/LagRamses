"""Recompute the published mass changes from the small G451 table."""
import csv
import gzip
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    with gzip.open(name, "rt") as f:
        return list(csv.DictReader(f))


def check(actual, expected):
    if not math.isclose(actual, expected, rel_tol=2.e-12, abs_tol=1.e-14):
        raise ValueError((actual, expected))


def verify():
    report = json.loads((HERE/"result.json").read_text())
    stage = report["stage"]
    rows = read(HERE/"cells.csv.gz")
    fixed = read(HERE/"sample.csv.gz")
    ids = [int(r["parent_id"]) for r in rows]
    if len(ids) != 2015 or sorted(set(ids)) != ids:
        raise ValueError("Invalid tracer membership")
    for r, original in zip(rows, fixed, strict=True):
        if r["parent_id"] != original["parent_id"] or r["inner"] not in ("0", "1"):
            raise ValueError("Parent cell identity differs")
        for m in "lq":
            check(float(r[m+"_fixed"]), float(original[m+"_"+stage]))
    for name, n in (("full", 2015), ("intersection", 175)):
        sample = rows if name == "full" else [r for r in rows if r["inner"] == "1"]
        ref = report["regions"][name]
        if len(sample) != n or ref["cells"] != n:
            raise ValueError("Unexpected selection")
        def mass(m, frame):
            return math.fsum(float(r[m+"_"+frame]) for r in sample)
        print(name, n, "mass changes in per cent")
        for code, label in (("fixed", "fixed"), ("l", "LCDM shift"), ("q", "QUMOND shift"), (None, "own shifts")):
            l, q = (mass(m, code or m)/mass(m, "initial")-1 for m in "lq")
            for m, f in (("l", l), ("q", q)):
                check(f, ref["fractional_change"][m][code or m])
            check(q-l, ref["q_minus_l_common_shift"][code] if code else ref["q_minus_l_individual_shifts"])
            print(f"{label:12s} {100*l:+.6f} {100*q:+.6f} {100*(l-q):+.6f}")


if __name__ == "__main__":
    verify()
