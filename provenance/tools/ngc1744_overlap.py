"""Exact convex overlap on the archived decimal NGC 1744 contrast tables."""
import csv
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


def solve_columns(columns, target):
    """Solve the selected full-column-rank system with rational elimination."""
    n = len(columns)
    matrix = [list(row) for row in zip(*columns, target, strict=True)]
    for k in range(n):
        pivot = next((i for i in range(k, len(matrix)) if matrix[i][k]), None)
        if pivot is None:
            raise ArithmeticError("Dependent active columns")
        matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
        matrix[k] = [v/matrix[k][k] for v in matrix[k]]
        for j, row in enumerate(matrix):
            if j != k:
                matrix[j] = [v-row[k]*w for v, w in zip(row, matrix[k], strict=True)]
    x = [matrix[k][-1] for k in range(n)]
    if any(v <= 0 for v in x) or any(sum(v*w for v, w in zip(row, x, strict=True)) != b
                                   for row, b in zip(zip(*columns), target, strict=True)):
        raise ArithmeticError("Inexact or nonpositive overlap")
    return x


def witness(left, right):
    """Use floating point only to locate candidate basis columns."""
    n = len(next(iter(left.values())))
    data = {**left, **right}
    if not n or len(data) != len(left)+len(right) or any(len(row) != n for row in data.values()):
        raise ValueError("Invalid contrast table")
    columns = {k: ([1, 0]+v if k in left else [0, 1]+[-x for x in v]) for k, v in data.items()}
    target = [1, 1]+[0]*n
    fit = linprog(np.zeros(len(columns)), A_eq=np.asarray(list(columns.values()), float).T,
                  b_eq=target, method="highs-ds", options={"primal_feasibility_tolerance":1.e-10})
    if fit.status == 2:
        return dict(status="no_candidate")
    if not fit.success:
        raise ArithmeticError(fit.message)
    keys = [key for key, value in zip(columns, fit.x, strict=True) if value > 0.]
    weights = solve_columns([[Fraction(x) for x in columns[key]] for key in keys], target)
    result = dict(status="exact_overlap", weights={k:str(w) for k,w in zip(keys, weights, strict=True)})
    record = json.loads(json.dumps(result))
    def average(group):
        active = [(k, Fraction(w)) for k,w in record["weights"].items() if k in group]
        if sum(w for _,w in active) != 1 or min(w for _,w in active) <= 0:
            raise ArithmeticError("Invalid rational weights")
        return [sum(w*group[k][j] for k,w in active) for j in range(n)]
    values = average(left)
    if values != average(right):
        raise ArithmeticError("Rational witness failed replay")
    result["common_kms"] = [str(x) for x in values]
    result["approximate_kms"] = list(map(float, values))
    return result


def main(root):
    report = json.loads((root/"los_margin.json").read_text())
    keys = list(map(tuple, report["resolved"]["triplets_kpc"]))
    if len(keys) != 3 or len(set(keys)) != 3 or len(set(report["scenarios"])) != 24:
        raise ValueError("Unexpected resolved aperture list")
    tables = {m:{} for m in ("qumond", "empirical", "control")}
    for label in report["scenarios"]:
        name, case = label.split("/")
        with (root/name/"beam_cases.csv").open(newline="") as stream:
            rows = [row for row in csv.DictReader(stream)
                    if row["case"] == case and row["morphology"] == "resolved" and row["control"] == "nfw"]
        for m, table in tables.items():
            column = []
            for key in keys:
                row, = [r for r in rows if tuple(float(r[k+"_kpc"]) for k in ("inner","middle","outer")) == key]
                if float(row["radial_kms"]) or float(row["sigma_kms"]) or float(row[m+"_side_difference_kms"]) <= 0:
                    raise ValueError("Expected cold rotation with the adopted orientation")
                column.append(Fraction(row[m+"_smoothed_los_kms"]))
            table[m+"/"+label] = column
    out = dict(triplets_kpc=keys)
    for mode, right in (("empirical", tables["empirical"]), ("nfw", tables["control"]),
                        ("union", {**tables["empirical"], **tables["control"]})):
        out[mode] = witness(tables["qumond"], right)
    if out["union"]["status"] != "exact_overlap" or out["nfw"]["status"] != "no_candidate":
        raise ArithmeticError("Rational overlap and the archived numerical margins disagree")
    return out


if __name__ == "__main__":
    import sys
    print(json.dumps(main(Path(sys.argv[1])), indent=2, allow_nan=False))
