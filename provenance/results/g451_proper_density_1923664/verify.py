"""Check compact measurements against independently summed level-eight histories."""
import csv
import gzip
import json
import math
from pathlib import Path

def rows(name):
    with gzip.open(name, "rt") as f:
        return list(csv.DictReader(f))

r = json.loads(Path("densities.json").read_text())
h = r["history"]
initial, final = ("extend","step621") if "step621" in h["l1"]["run"] else ("step621","z39")
base = rows("parent_cells.csv.gz")
old = base if initial == "extend" else rows(initial+".csv.gz")
new = rows(final+".csv.gz")
for table in (old,new):
    assert [row["parent_id"] for row in table] == [row["parent_id"] for row in base]
skip = set(r["excluded_parent_ids"])
assert len(base) == 2015 and len(skip) + r["common_parents"] == len(base)
assert len(r["scales"]) == 5
for zone in ("full", "inner", "outer"):
    ids = [i for i,b in enumerate(base) if int(b["parent_id"]) not in skip
           and (zone=="full" or int(b["intersection"]) == int(zone=="inner"))]
    if not ids:
        assert all(level[zone] is None for level in r["scales"].values())
        continue
    for model in "lq":
        x = [float(old[i][model+"_"+initial]) for i in ids]
        y = [float(new[i][model+"_"+final]) for i in ids]
        v = (h[model+"1"]["aexp"]/h[model+"0"]["aexp"])**3
        ratio = math.fsum(y)/math.fsum(x)
        for level in range(8,13):
            row = r["scales"][str(level)][zone]
            d = row[model]
            assert d["sites"] == len(ids)*8**(level-8)
            assert 0 <= row["proper_gain_both"] <= d["proper_gain"] <= d["mass_gain"] <= d["sites"]
            assert (d["peak_proper_ratio"] > 1) == (d["proper_gain"] > 0)
            assert 0 <= d["final_mass_fraction_proper_gain"] <= 1
            assert math.isclose(d["mass_ratio"],ratio,rel_tol=1.e-10)
            assert math.isclose(d["proper_mean_ratio"],ratio/v,rel_tol=1.e-10)
            if level == 8:
                assert sum(a < b for a,b in zip(x,y)) == d["mass_gain"]
                assert sum(a*v < b for a,b in zip(x,y)) == d["proper_gain"]
        print(zone,model,len(ids),f"mass {ratio:.8f} proper {ratio/v:.8f}",
              f"max L12 ratio {d['peak_proper_ratio']:.8f}",d["mass_gain"],d["proper_gain"])
for level in r["scales"].values():
    for model in "lq":
        for key in ("sites","mass_gain","proper_gain","near_equal_proper"):
            assert level["full"][model][key] == sum(level[z][model][key] for z in ("inner","outer") if level[z])
