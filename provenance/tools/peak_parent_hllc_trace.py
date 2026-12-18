"""Read the two HLLC stages from replay 1773663 without inferring missing cell data."""
import json
import math
from pathlib import Path
import sys

count = int(sys.argv[1])
assert 1 <= count <= 311
rows, events = {}, {}
for rank in range(16):
    for line in Path(f"rank_{rank}.log").read_text().splitlines():
        if not line.startswith("RAR_QUMOND_HLLC_"):
            continue
        x = line.split()
        if int(x[1]) >= count:
            break
        i, level, owner, stage = map(int, x[1:5])
        assert level == 8 and owner == rank+1 and stage in (0, 1)
        key = i, owner, stage
        if x[0] == "RAR_QUMOND_HLLC_CELL_V1":
            cell = int(x[5])
            v = list(map(float, x[6:]))
            assert len(v) == 12 and all(map(math.isfinite, v))
            assert cell > 0 and min(v[:3]) > 0 and v[3] <= 0
            assert (key, cell) not in events
            events[key, cell] = v
            continue
        assert x[0] == "RAR_QUMOND_HLLC_V1" and key not in rows
        leaves, worst, neg, alt, healed, floors, bad = map(int, x[5:12])
        v = list(map(float, x[12:]))
        assert len(v) == 7 and all(map(math.isfinite, v)) and not bad
        assert v[0] > 0 and math.isclose(v[6], 0.085*256)
        samples = {c: a for (k,c),a in events.items() if k == key}
        assert neg == len(samples) and neg <= 8
        if neg:
            # 1773663 resets leaves and worst on a nonpositive value.
            # Only the independent cell IDs and energies are usable here.
            assert min(a[3] for a in samples.values()) == v[1]
        else:
            assert leaves == 256**3//16 and worst > 0 and v[1] > 0
        rows[key] = (v, floors, neg, alt, samples)

assert len(rows) == count*32
assert all(key in rows for key, cell in events)
pairs = []
with open("minima.tsv","w") as out:
    print("step_1based initial after_flux after_kick below_floor neg_flux neg_kick fixed_flux_nonpositive max_abs_kick_min_change".replace(" ","\t"), file=out)
    for i in range(count):
        pre, post = [[rows[i,r,s] for r in range(1,17)] for s in (0,1)]
        for r,(a,b) in enumerate(zip(pre,post),1):
            assert a[0][0] == b[0][0] and a[1] == b[1]
            for c in sorted(a[4].keys() | b[4].keys()):
                u,v = a[4].get(c), b[4].get(c)
                if u and v:
                    assert u[:3] == v[:3] and u[6:8] == v[6:8]
                first = u or v
                pairs.append(dict(step=i+1,owner=r,cell=c,rho0=first[0],rho=first[1],
                                  initial=first[2],floor=first[6],after_flux=u[3] if u else None,
                                  after_kick=v[3] if v else None,
                                  fixed_flux_estimate=u[4] if u else None,
                                  old_momentum_work=first[5]))
        print(i+1,min(a[0][0] for a in pre),min(a[0][1] for a in pre),min(b[0][1] for b in post),
              sum(a[1] for a in pre),sum(a[2] for a in pre),sum(b[2] for b in post),
              sum(a[3] for a in pre),max(abs(a[0][1]-b[0][1]) for a,b in zip(pre,post)),
              sep="\t",file=out)
result = dict(steps=count,records=len(rows),nonpositive_stage_records=len(events),
              first_nonpositive_step=pairs[0]["step"] if pairs else None,cells=pairs,
              ignored_bad_count_and_argmin_rows=sum(bool(row[2]) for row in rows.values()))
if count == 311:
    rc = int(Path("hydro_exit.txt").read_text())
    result["hydro_exit"] = rc
    if rc:
        assert pairs and "nonpositive raw evolving gas internal energy" in Path("events.txt").read_text()
    else:
        assert not pairs
print(json.dumps(result,indent=2,allow_nan=False))
