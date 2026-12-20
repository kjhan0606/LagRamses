"""Sum the logged flux and first-kick energy budgets across ranks independently."""
from decimal import Decimal, getcontext
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

getcontext().prec = 60
N = int(sys.argv[1])
assert N in (1400,1448)
cells = 256**3
tags = ("PEAK_TOTAL", "PEAK_WORK", "PEAK_EINT_STAGE", "WIDE_TOTAL", "WIDE_WORK")
limits = (1.e-11,1.e-16,1.e-16,1.e-16,1.e-21)


def read(root, rank, wide, digests):
    keep = tags if wide else tags[:3]
    digest = sha256()
    with (Path(root)/f"rank_{rank}.log").open("rb") as f:
        for raw in f:
            if not raw.startswith((b"PEAK_",b"WIDE_")):
                continue
            w = raw.decode("ascii").split()
            if w[0] not in keep:
                continue
            assert int(w[1]) == rank+1
            step = int(w[2])
            if step >= N:
                assert step == N and N == 1400
                break
            digest.update(raw)
            yield step, w[0], w[3:]
        else:
            assert N == 1448
    digests[f"{root}/rank_{rank}.log"] = digest.hexdigest()


def aggregate(root, wide, digests):
    # Accumulate each term separately before taking the difference. Preserve
    # every bit of the logged doubles, and parse the wide records as decimals.
    sizes = [0]*N
    low = [math.inf]*7
    bad = [0]*N
    errors = [0.]*N
    totals = {k:[[Decimal(0)]*6 for _ in range(N)] for k in (["binary64","wide"] if wide else ["binary64"])}
    for rank in range(16):
        seen = [0]*N
        minima = []
        next_step = 0
        for step, name, fields in read(root,rank,wide,digests):
            assert 0 <= step < N
            if name == "PEAK_EINT_STAGE":
                level, stage, size, neg, cell = map(int,fields[:5])
                minimum, deficit = map(float,fields[5:])
                assert level == 8 and math.isfinite(minimum) and math.isfinite(deficit)
                assert step==next_step and stage == len(minima)
                minima.append(minimum)
                low[stage] = min(low[stage],minimum)
                if stage != 1:
                    assert minimum>0 and neg==0 and deficit==0
                if stage == 6:
                    next_step += 1
                    sizes[step] += size
                    for i,j in ((2,3),(5,6)):
                        x,y = minima[i], minima[j]
                        bad[step] += int(not math.isclose(x,y,rel_tol=1.e-8,abs_tol=1.e-22))
                        errors[step] = max(errors[step], abs(x-y)/max(x,y))
                    minima.clear()
                continue
            key = "wide" if name.startswith("WIDE_") else "binary64"
            row = totals[key][step]
            work = name.endswith("WORK")
            stage = None if work else int(fields.pop(0))
            if not work and stage not in (0,3):
                continue
            bit = (2 if work else int(stage==3)) + 3*int(key=="wide")
            assert not seen[step] & (1<<bit)
            seen[step] |= 1<<bit
            values = [Decimal(x) if key=="wide" else Decimal.from_float(float(x)) for x in fields]
            if work:
                values.insert(0,Decimal(0))
            assert len(values)==5 and all(v.is_finite() for v in values)
            if stage == 0:
                row[5] += values[4]
            for i,v in enumerate(values):
                row[i] += v if stage==3 else -v
        assert not minima and next_step==N
        assert set(seen) == {63 if wide else 7}
    assert set(sizes)=={cells}
    report = dict(thermal_mismatches=sum(bad), worst_thermal_relative=max(errors),
                  minima_by_stage=low)
    for key, rows in totals.items():
        maxima = [float(max(abs(r[j]) for r in rows)/cells) for j in range(5)]
        assert all(r[5]>0 for r in rows)
        failed = [i for i,r in enumerate(rows) if abs(float(r[4]/cells))>=limits[4]]
        report[key] = dict(maxima=maxima, failed_energy=len(failed), first_failed=failed[0] if failed else None,
                           worst_step=max(range(N),key=lambda i:abs(rows[i][4])),
                           worst_fraction=float(max(abs(r[4])/r[5] for r in rows)),
                           cumulative_absolute=float(sum(abs(r[4]) for r in rows)/cells))
    return report


digests = {}
old = aggregate("failed",False,digests)
new = aggregate("replay",True,digests)
assert old["binary64"]["first_failed"] == 933
if N==1448:
    assert old["binary64"]["failed_energy"] == 390 and old["thermal_mismatches"]==12
    logged = json.loads(Path("replay/precision.json").read_text())
    assert new["thermal_mismatches"] == logged["thermal_mismatches"]
    assert new["binary64"]["failed_energy"] == logged["binary64_failed_steps"]
    for a,b in zip(new["wide"]["maxima"],logged["maximum"],strict=True):
        assert math.isclose(a,b,rel_tol=1.e-12,abs_tol=1.e-50)
Path("record_hashes.json").write_text(json.dumps(digests,indent=2)+"\n")
print(json.dumps(dict(intervals=N,failed_reference=old,replay=new,
                      scope="Transport and first kick only. No certification of the failed reference."),
                 indent=2,allow_nan=False),flush=True)
assert new["thermal_mismatches"]==0
assert all(a<b for a,b in zip(new["wide"]["maxima"],limits,strict=True))
