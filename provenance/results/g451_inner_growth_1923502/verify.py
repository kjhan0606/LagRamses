"""Audit pair IDs and reproduce gas mass differences from the archived tables."""
import csv
import gzip
import json
from math import fsum, isclose
from pathlib import Path
from statistics import pstdev


def check(a, b):
    if not isclose(a, b, rel_tol=1e-12, abs_tol=2e-11):
        raise ValueError((a, b))


def main():
    summary = json.loads(Path("comparison.json").read_text())
    history = Path("../g451_region_history_1860287")
    origin = Path("../zoom_inner_origins_1804608")
    translated = Path("../g451_translated_mass_1923404")
    with gzip.open(translated/"cells.csv.gz", "rt") as stream:
        rows = {int(r["parent_id"]): r for r in csv.DictReader(stream)}
    with gzip.open(history/"parent_cells.csv.gz", "rt") as stream:
        old = {int(r["parent_id"]): r for r in csv.DictReader(stream)}
    with open(origin/"membership.csv") as stream:
        reader = csv.DictReader(stream)
        names = reader.fieldnames[2:]
        sels = {k: set() for k in names}
        for r in reader:
            if int(r["group"]) == 451:
                for k in names:
                    if int(r[k]):
                        sels[k].add(int(r["parent_id"]))
    pool = set(rows)-set.union(*sels.values())
    inner = sels["intersection"] = set.intersection(*sels.values())
    if (len(rows), len(pool), len(inner)) != (2015, 1792, 175) or set(rows) != set(old):
        raise ValueError("Invalid cell set")
    if inner != {i for i, r in rows.items() if r["inner"] == "1"}:
        raise ValueError("Incorrect inner selection")

    def audit(group, ref):
        if not group:
            if ref is not None:
                raise ValueError("Empty selection has measurements")
            return
        if len(group) != ref["n"]:
            raise ValueError("Invalid count")
        for j, m in enumerate("lq"):
            base = fsum(float(rows[k][m+"_initial"]) for k in group)
            check(base/len(group)-1, ref["delta"][j])
            for key in ("epoch", "resume", "extend", "fixed", "l", "q", "own"):
                data = old if key in ("epoch", "resume", "extend") else rows
                column = m+"_"+(m if key == "own" else key)
                end = fsum(float(data[k][column]) for k in group)
                check(100*(end/base-1), ref["growth_pct"][key][j])

    for name, group in dict(sels, pool=pool, full=set(rows)).items():
        audit(group, summary["population"][name])
    cols = ["l_initial", "q_initial"]
    sd = [pstdev(float(r[c]) for r in rows.values()) for c in cols]
    for j, scale in enumerate(sd):
        check(scale, summary["sd"][j])
    print("selection mode limit pairs | LCDM (%) target control difference | QUMOND (%) target control difference")
    for mode in ("l", "lq"):
        entries = summary[mode]
        required = {(name, w) for name in sels for w in (0.05, 0.1, 0.2)}
        for r in entries:
            name, w = r["selection"], r["width"]
            required.remove((name, w))
            a, b = ({p[j] for p in r["ids"]} for j in (0, 1))
            if (not a <= sels[name] or not b <= pool
                    or len(a) != len(b) or len(a) != len(r["ids"]) or len(a) != r["n"]):
                raise ValueError("Pair reused or misplaced")
            audit(a, r["target"])
            audit(b, r["control"])
            audit(sels[name]-a, r["unmatched"])
            if not a:
                print(name, mode, w, 0)
                continue
            for j, col in enumerate(cols):
                gap = max(abs(float(rows[x][col])-float(rows[y][col]))/sd[j] for x, y in r["ids"])
                check(gap, r["max_gap_sd"][j])
                if j < len(mode) and gap > w+1e-11:
                    raise ValueError("Density tolerance violated")
            t, c = (r[k]["growth_pct"]["own"] for k in ("target", "control"))
            print(name, mode, w, len(a), *(f"{v:+.6f}" for p, q in zip(t, c) for v in (p, q, p-q)))
        if required:
            raise ValueError("Missing centre or tolerance")


if __name__ == "__main__":
    main()
