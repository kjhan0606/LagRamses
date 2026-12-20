"""Check transport from wide rank sums and keep the original inventory for comparison."""
from decimal import Decimal as D, getcontext
import json
from pathlib import Path
import re
import sys

getcontext().prec = 60
n = 256**3
steps = int(sys.argv[1])
assert steps == 2 or 360 <= steps <= 511
reference = Path(sys.argv[2])
threshold = list(map(D, ("1e-11","1e-16","1e-16","1e-16","1e-21")))
sums = [[[D(0)]*5 for _ in range(3)] for _ in range(steps)]
work = [[D(0)]*5 for _ in range(steps)]
prediction_changes = []
for rank in range(8):
    name = f"rank_{rank}.log"
    lines = Path(name).read_text().splitlines()
    if rank == 0:
        records = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+", "\n".join(lines))
        assert len(records) == 8*steps+1
    if steps == 2:
        def stages(rows):
            return [r.split() for r in rows if r.startswith(("PEAK_EINT_STAGE ", "PEAK_WORK ", "PEAK_LIMIT "))]
        for a,b in zip(stages(lines), stages((reference/name).read_text().splitlines()), strict=True):
            if a != b:
                # Only the unwritten stage-2 work prediction can round differently.
                # All committed stages, impulse, work and limiter checks stay exact.
                assert a[0]=="PEAK_EINT_STAGE" and a[4]=="2" and a[:8]+a[9:]==b[:8]+b[9:]
                shift = abs(D(a[8])/D(b[8])-1)
                assert shift < D("1e-12")
                prediction_changes.append(dict(rank=rank+1,step=int(a[2]),fraction=float(shift)))
    for tag, width in (("WIDE_TOTAL",5), ("WIDE_WORK",4), ("PEAK_WORK",4)):
        rows = [line.split() for line in lines if line.startswith(tag+" ")]
        both = width == 5
        assert len(rows) == steps*(2 if both else 1)
        for i,row in enumerate(rows):
            step = i//2 if both else i
            assert [int(x) for x in row[1:3]] == [rank+1,step]
            if both:
                assert int(row[3]) == 3*(i%2)
            values = [D(x) for x in row[4 if both else 3:]]
            assert len(values)==width and all(x.is_finite() for x in values)
            dest = work[step] if tag=="PEAK_WORK" else sums[step][i%2 if both else 2]
            for j,x in enumerate(values,5-width):
                dest[j] += x/n
    thermal = [s.split() for s in lines if s.startswith("PEAK_EINT_STAGE ")]
    assert len(thermal)==6*steps
    for t in range(steps):
        predicted, committed = thermal[6*t+2:6*t+4]
        assert predicted[5:7]==committed[5:7]
        for x,y in zip(predicted[8:],committed[8:],strict=True):
            assert abs(D(x)-D(y)) <= max(D("1e-22"),D("1e-8")*max(abs(D(x)),abs(D(y))))

def residual(before,after,source):
    return [b-a-g for a,b,g in zip(before,after,source,strict=True)]

wide, ordinary, offsets = [], [], []
for t,(pre,post,kick) in enumerate(sums):
    i=8*t
    assert records[i+1:i+4:2]==["before_stellar_transport","after_stellar_transport"]
    before,after = [[D(x) for x in records[k].split()[3:8]] for k in (i+2,i+4)]
    for a,b in ((before,pre),(after,post),(work[t],kick)):
        # Verify that both diagnostics measure the same extensive quantities.
        delta = [abs(x-y) for x,y in zip(a,b,strict=True)]
        assert all(d<=max(lim,abs(y)*D("1e-10")) for d,y,lim in zip(delta,b,threshold)), (t,delta)
        offsets.append(delta)
    ordinary.append(residual(before,after,work[t]))
    wide.append(residual(pre,post,kick))

def describe(rows):
    return dict(max_abs=[float(max(map(abs,col))) for col in zip(*rows)],
                peak_energy_step=max(range(steps),key=lambda t:abs(rows[t][-1])),
                failed_steps=[i for i,row in enumerate(rows)
                              if any(abs(x)>=limit for x,limit in zip(row,threshold))])
result = dict(steps=steps,limits=list(map(float,threshold)),wide=describe(wide),
              printed_inventory=describe(ordinary),max_disagreement=[float(max(col)) for col in zip(*offsets)],
              committed_rows_identical=True if steps==2 else None,
              prediction_changes=prediction_changes)
print(json.dumps(result,indent=2,allow_nan=False),flush=True)
assert not result["wide"]["failed_steps"], result["wide"]
