"""Replay the clock calculations from archived reports and short log excerpts."""
import json
import math
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Run without -O")
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]/'tools'))
from g451_chain_capacity import report
from g451_budget import interval

def read(name):
    return json.loads((here/name).read_text())

assert report(here.parent) == read('scenarios.json')
states = {row['id']:row['state'] for row in read('queue.json')['jobs']}
assert states[(here/'job.txt').read_text().strip()] == 'PENDING'
for model, sample in read('l12_controls.json').items():
    assert states[sample['job']] == 'RUNNING'
    rows = sample['rows']
    assert len(rows) == 13
    last = rows[-1]
    estimate = sample['estimate']
    assert last['step'] == estimate['completed_steps'] and last['a'] == estimate['scale_factor']
    for prev, current in zip(rows, rows[1:]):
        assert current['step'] == prev['step']+1
        assert current['a'] > prev['a'] and current['run_s'] > prev['run_s']
    for n in (4, 12):
        window = estimate['timing_windows'][str(n)]
        first = rows[-n-1]
        duration = (last['run_s']-first['run_s'])/n
        advance = interval(model,first['a'],last['a'],sample['background'])
        gap = interval(model,last['a'],sample['target'],sample['background'])
        steps = math.ceil(n*gap/advance)
        assert window['steps_remaining'] == steps
        assert window['coarse_step_seconds'] == duration
        assert math.isclose(window['remaining_hours'],steps*duration/3600,rel_tol=1.e-12)
print('Matched both L12 log samples and the original G451 controller forecasts.')
