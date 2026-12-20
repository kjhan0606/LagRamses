"""Compare time coverage and thermal alerts with the same-limiter reference."""
import json
from pathlib import Path
import re
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from g434_slope_pair import measure,check_start


def intervals(log,n):
    pattern = r'\[RAR_FRW_CLOCK\] level=8 end=\s*(\S+) dt=\s*(\S+)'
    rows = [(float(t),float(dt)) for t,dt in re.findall(pattern,log)]
    assert len(rows)==n and all(dt>0 for t,dt in rows)
    assert all(abs(t-dt-last)<1.e-11 for (last,_),(t,dt) in zip(rows,rows[1:]))
    return rows


limiter = sys.argv[2] if len(sys.argv) >= 3 else "minmod"
steps = int(sys.argv[3]) if len(sys.argv) == 4 else 18
assert steps in (18, 38)
assert limiter in ("moncen", "minmod") and Path(sys.argv[1]).parent.name == limiter
ref = json.loads(Path('reference.json').read_text())[limiter]
assert ref['levels']
logs = [Path(f'trial/rank_{i}.log').read_text() for i in range(8)]
trial = measure('\n'.join(logs),steps)
check_start(trial,ref)
old = intervals(Path(sys.argv[1]).read_text(),8)
new = intervals(logs[0],steps)
assert abs(old[0][0]-old[0][1]-new[0][0]+new[0][1])<1.e-11
first_ratio = new[0][1]/old[0][1]
assert 0<first_ratio<1
reached = trial['aexp'][-1]>=ref['aexp'][-1]
if trial['levels'] or trial['nonpositive_global_reports']:
    status = 'alerts_in_reduced_courant_trial'
elif reached:
    status = 'no_recorded_alert_over_reference_span'
else:
    status = 'incomplete_time_coverage'
print(json.dumps(dict(status=status,limiter=limiter,first_dt_ratio=first_ratio,ref_dt=[d for _,d in old],
                      trial_dt=[d for _,d in new],covers_reference=reached,reference=ref,trial=trial,
                      scope='Whole-run alerts, no claim of matching epochs for individual alerts.'),
                 indent=2,allow_nan=False))
