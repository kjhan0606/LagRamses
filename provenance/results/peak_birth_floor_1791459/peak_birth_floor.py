"""Separate the minimum birth level from permission to create fine grids."""
import csv
import json

import h5py
import numpy as np
from peak_birth_fields import ROOT, load, compare


def census(path, finest):
    result = {}
    with h5py.File(path) as f:
        for lev in range(3, finest+1):
            flags = f[f"amr/level_{lev}/son_flag"][:]
            h = f[f"hydro/level_{lev}"]
            rho = h["uold_1"][:]
            inside = h["uold_19"][:] > .5*rho
            leaf = flags == 0
            result[lev] = dict(leaves=int(leaf.sum()), exterior=int((leaf & ~inside).sum()),
                               mass=rho[leaf].sum()/8**lev, exterior_mass=rho[leaf & ~inside].sum()/8**lev)
    return result


runs = {}
records = {}
for level, job in ((7,1791360), (6,1791451)):
    root = ROOT/f"peak_birth_release_{job}"
    report = json.loads((root/"summary.json").read_text())
    for mode in ("held","early"):
        key = f"{level}_{mode}"
        data, depth, stats = load(mode, 160, job=job, birth_level=level)
        np.testing.assert_allclose(stats["epoch"], records.get("7_held",stats)["epoch"], rtol=1e-12,atol=0)
        row = report[mode]
        assert not any(row["sinks"])
        birth = [int(i) for i,x in enumerate(row["stars"]) if x]
        stats["first_stellar_step"] = min(birth,default=None)
        stats["levels"] = census(root/mode/"output_00001/data_00001.h5",row["finest"])
        np.testing.assert_allclose(sum(r["mass"] for r in stats["levels"].values()),stats["gas_mass"],rtol=1e-11)
        if "selection" in row:
            stats["selection"] = row["selection"]
            assert sum(v["stars"] for v in row["selection"].values())==stats["stars"]
            formed = sum(v["birth_mass"] for v in row["selection"].values())
            stats["stellar_mass_loss"] = formed-stats["star_mass"]
            assert stats["stellar_mass_loss"] >= -1.e-14
        runs[key] = (data,depth)
        records[key] = stats
comparisons = []
for left, right in (("6_held","7_held"), ("6_early","7_early"), ("7_held","7_early"), ("6_held","6_early")):
    x,u = runs[left]
    y,v = runs[right]
    for region in ("box","central_eighth"):
        comparisons.append(dict(left=left,right=right,region=region,**compare(x,y,u,v,region)))
with open("changes.csv","x") as stream:
    writer = csv.DictWriter(stream,fieldnames=list(comparisons[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(comparisons)
print(json.dumps(records,indent=2,allow_nan=False))
