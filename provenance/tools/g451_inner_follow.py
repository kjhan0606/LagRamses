"""Follow the initial G451 density pairs at z=39 without selecting new cells."""
import csv
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from math import fsum, isclose, isfinite
from pathlib import Path


def read(name):
    with gzip.open(name, "rt") as stream:
        rows = list(csv.DictReader(stream))
    by_id = {int(r["parent_id"]): r for r in rows}
    if len(rows) != 2015 or len(by_id) != len(rows):
        raise ValueError("Expected one row per G451 origin")
    return by_id


def groups(choice, inner, excluded):
    pairs = choice["ids"]
    a, b = ({p[j] for p in pairs} for j in range(2))
    if (len(a) != len(b) or len(a) != len(pairs) or len(a) != choice["n"]
            or not a <= inner or b & excluded):
        raise ValueError("Invalid original selection")
    return {"target": a, "control": b, "unmatched": inner-a}


def mass(rows, key, subset):
    values = [float(rows[i][key]) for i in subset]
    if not values or any(x <= 0 or not isfinite(x) for x in values):
        raise ValueError("Missing or invalid gas mass")
    return fsum(values)


def history(start, earlier, later):
    return {"z99_to_z49": 100*(earlier/start-1), "z49_to_z39": 100*(later/earlier-1),
            "z99_to_z39": 100*(later/start-1)}


def measure(m):
    old, new = read("cells49.csv.gz"), read("cells39.csv.gz")
    if old.keys() != new.keys() or any(old[i][k] != new[i][k] for i in old
                                       for k in ("inner", m+"_initial")):
        raise ValueError("Registration or initial masses changed")
    inner = {i for i in old if int(old[i]["inner"])}
    with open("membership.csv") as stream:
        rows = csv.DictReader(stream)
        names = rows.fieldnames[2:]
        excluded = {int(r["parent_id"]) for r in rows if r["group"] == "451"
                    and any(int(r[n]) for n in names)}
    if len(inner) != 175 or len(excluded) != 223 or not inner <= excluded:
        raise ValueError("Parent region differs")
    ref = json.loads(Path("comparison.json").read_text())
    selected = [r for r in ref["lq"] if r["selection"] == "intersection"]
    if [(r["width"], r["n"]) for r in selected] != [(0.05, 111), (0.10, 148), (0.20, 161)]:
        raise ValueError("Original density tolerances differ")
    report = []
    for choice in selected:
        samples = groups(choice, inner, excluded)
        for frame in ("fixed", "own"):
            key = m+"_"+(m if frame == "own" else frame)
            values = {}
            for g, subset in samples.items():
                values[g] = history(mass(old, m+"_initial", subset), mass(old, key, subset),
                                    mass(new, key, subset))
                check = choice[g]["growth_pct"][frame]["lq".index(m)]
                if not isclose(values[g]["z99_to_z49"], check, rel_tol=0., abs_tol=2.e-11):
                    raise ValueError("Did not recover the earlier growth")
            diff = {k: v-values["control"][k] for k, v in values["target"].items()}
            report.append(dict(frame=frame, width=choice["width"], n=choice["n"],
                               growth_pct=values, inner_minus_control_pp=diff))
    return report


def check_epoch(status):
    if status["stage"] != "z39" or any(
            not isclose(status["tracer"][m]["aexp"], 1/40, rel_tol=1e-11) for m in "lq"):
        raise ValueError("Expected both verified outputs at z=39")


if __name__ == "__main__":
    check_epoch(json.loads(Path("result39.json").read_text()))
    with ProcessPoolExecutor(2) as workers:
        result = dict(zip("lq", workers.map(measure, "lq"), strict=True))
    Path("follow.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
