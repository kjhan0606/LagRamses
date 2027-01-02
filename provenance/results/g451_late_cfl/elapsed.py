"""Partition the wall clock for the 16 named Slurm jobs without double counting."""
import csv
from datetime import datetime, timedelta
from pathlib import Path

rows = list(csv.DictReader(Path(__file__).with_name("times.psv").open(), delimiter="|"))
if len({r['JobID'] for r in rows}) != len(rows) or len(rows) != 16:
    raise ValueError("Expected the 16 archived allocations")
parse = datetime.fromisoformat
first = min(parse(r['Submit']) for r in rows)
runs = []
for row in rows:
    start = parse(row['Start'])
    end = start + timedelta(seconds=int(row['ElapsedRaw']))
    if row['State'] != 'RUNNING' and end != parse(row['End']):
        raise ValueError(row['JobID'])
    runs.append((start, end, row['State']))
times = sorted({first} | {t for a,b,_ in runs for t in (a,b)})
categories = {}
for a,b in zip(times,times[1:]):
    active = [s for begin,end,s in runs if begin<=a<end]
    label = ('overlap' if len(active)>1 else active[0] if active else 'gap')
    categories[label] = categories.get(label,0) + (b-a).total_seconds()
if sum(categories.values()) != (times[-1]-first).total_seconds():
    raise ValueError("Time partition failed")
print(first,times[-1], 'KST')
print('total hours', round(sum(categories.values())/3600,3))
for name, seconds in categories.items():
    print(name, round(seconds/3600,3))
print('unsuccessful job hours including overlaps',round(sum((b-a).total_seconds() for a,b,s in runs
      if s in ('FAILED','NODE_FAIL'))/3600,3))
