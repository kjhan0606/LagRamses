"""Use all maps for each native triplet and retain sign changes."""
import csv
from pathlib import Path
import sys

base,out=map(Path,sys.argv[1:])
src=base/"dwarf_native_pairs_1755488/products"
with (src/"models.csv").open() as f:
    rows=list(csv.DictReader(f))
with (src/"pairs.csv").open() as f:
    pairs=list(csv.DictReader(f))
out.mkdir()
with (out/"sign.csv").open("x",newline="") as f:
    writer=csv.writer(f,lineterminator="\n")
    writer.writerow(["group","rings","q_nfw_min","q_nfw_max","q_dc14_min","q_dc14_max","joint_sign","matches_020"])
    for group,rings in sorted(set((r["group"],r["rings"]) for r in rows)):
        sub=[r for r in rows if r["rings"]==rings and r["group"]==group]
        assert len(sub)==(2 if group=="primary" else 16)
        bounds=[fn(float(r[f"q_{family}_{fn.__name__}"]) for r in sub)
                for family in ("nfw","dc14") for fn in (min,max)]
        sign="positive" if min(bounds)>0 else "negative" if max(bounds)<0 else "mixed"
        matches=[r for r in pairs if r["rings"]==rings and float(r["ml52"])==float(r["ml133"])==.5
                 and float(r["worst"])<=.20]
        writer.writerow([group,rings,*bounds,sign,len(matches)])
with (out/"near.csv").open("x",newline="") as f:
    w=csv.DictWriter(f,fieldnames=pairs[0],lineterminator="\n")
    w.writeheader()
    near=[r for r in pairs if float(r["ml52"])==float(r["ml133"])==.5 and float(r["worst"])<=.20]
    assert len(near)==6
    w.writerows(near)
