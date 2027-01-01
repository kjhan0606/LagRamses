"""Compare later gas growth at matched initial densities inside the G451 trace."""
import csv
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import linear_sum_assignment


def match(x, target, pool, width):
    """Maximise pair count, then minimise summed squared distances in SD units."""
    if (x.ndim != 2 or len(target) != len(x) or len(pool) != len(x)
            or target.dtype != bool or pool.dtype != bool or (target & pool).any()
            or not (target.any() and pool.any()) or not np.isfinite(x).all()
            or not 0 < width <= 1):
        raise ValueError("Invalid matching problem")
    a, b = map(np.flatnonzero, (target, pool))
    delta = np.abs(x[a, None, :] - x[b])
    valid = (delta <= width).all(axis=2)
    # One unmatched row costs more than all permitted real pairs combined.
    penalty = len(a)*x.shape[1] + 1
    cost = np.full((len(a), len(b)+len(a)), float(penalty))
    cost[:, :len(b)] = np.where(valid, (delta**2).sum(axis=2), np.inf)
    i, j = linear_sum_assignment(cost)
    keep = j < len(b)
    return a[i[keep]], b[j[keep]]


def load():
    def read(name):
        with gzip.open(name, "rt") as f:
            return list(csv.DictReader(f))
    cells, old = map(read, ("cells.csv.gz", "parent_cells.csv.gz"))
    ids = np.array([int(r["parent_id"]) for r in cells])
    if (len(ids) != 2015 or min(np.diff(ids)) <= 0
            or ids.tolist() != [int(r["parent_id"]) for r in old]):
        raise ValueError("Cell identifiers disagree")
    with open("membership.csv") as f:
        rows = csv.DictReader(f)
        names = rows.fieldnames[2:]
        flags = np.zeros((len(ids), 5), bool)
        seen = set()
        for row in rows:
            if row["group"] != "451":
                continue
            k = int(row["parent_id"])
            j = int(ids.searchsorted(k))
            values = [int(row[n]) for n in names]
            if (k in seen or j == len(ids) or ids[j] != k or len(values) != 5
                    or not set(values) <= {0, 1}):
                raise ValueError("Invalid centre catalogue")
            seen.add(k)
            flags[j] = values
    masks = {"intersection": flags.all(axis=1), **dict(zip(names, flags.T, strict=True))}
    union = flags.any(axis=1)
    inner = masks["intersection"]
    if (inner.sum() != 175 or union.sum() != 223
            or inner.astype(int).tolist() != [int(r["inner"]) for r in cells]
            or inner.astype(int).tolist() != [int(r["intersection"]) for r in old]
            or union.astype(int).tolist() != [int(r["union"]) for r in old]):
        raise ValueError("Inner selections disagree")
    def mass(rows, suffix):
        m = np.array([[float(r[model+"_"+suffix]) for model in "lq"] for r in rows])
        if not np.isfinite(m).all() or m.min() <= 0:
            raise ValueError("Nonphysical gas mass")
        return m
    start = mass(cells, "initial")
    np.testing.assert_allclose(start, mass(old, "initial"), rtol=1e-13, atol=0)
    stages = {s: mass(old, s) for s in ("epoch", "resume", "extend")}
    stages.update({s: mass(cells, s) for s in ("fixed", "l", "q")})
    stages["own"] = np.column_stack((stages["l"][:, 0], stages["q"][:, 1]))
    return ids, masks, ~union, start, stages


def measure(start, stages, rows):
    if not len(rows):
        return None
    initial = start[rows].sum(axis=0)
    return dict(n=len(rows), delta=(initial/len(rows)-1).tolist(),
                growth_pct={s: (100*(m[rows].sum(axis=0)/initial-1)).tolist()
                            for s, m in stages.items()})


def analyse(mode):
    ids, masks, pool, start, stages = load()
    sd = start.std(axis=0)
    if (sd <= 0).any():
        raise ValueError("Degenerate density range")
    z = (start-start.mean(axis=0))/sd
    report = {"sd": sd.tolist(), "population": {}, "pairs": []}
    for name, select in {**masks, "pool": pool, "full": np.ones(len(ids), bool)}.items():
        report["population"][name] = measure(start, stages, np.flatnonzero(select))
    for name, select in masks.items():
        for width in (0.05, 0.10, 0.20):
            a, b = match(z[:, :len(mode)], select, pool, width)
            other = np.setdiff1d(np.flatnonzero(select), a)
            report["pairs"].append(dict(
                selection=name, width=width, n=len(a), target=measure(start, stages, a),
                control=measure(start, stages, b), unmatched=measure(start, stages, other),
                max_gap_sd=np.abs(z[a]-z[b]).max(axis=0).tolist() if len(a) else None,
                ids=np.column_stack((ids[a], ids[b])).tolist()))
    return report


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as workers:
        cases = ("l", "lq")
        a, b = workers.map(analyse, cases)
    if a["population"] != b["population"] or a["sd"] != b["sd"]:
        raise ValueError("Inconsistent cell catalogues")
    result = dict(numpy=np.__version__, scipy=scipy.__version__, sd=a["sd"],
                  population=a["population"], l=a["pairs"], lq=b["pairs"])
    Path("comparison.json").write_text(json.dumps(result, indent=1, allow_nan=False)+"\n")
