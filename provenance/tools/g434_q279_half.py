"""Check clocks, source inventories and cooling over the entire failed interval."""
from pathlib import Path
import json
import re
import sys
import numpy as np

sys.path.insert(0, str(Path.cwd()))
from check import close, inventory, records, write

ref = json.loads(Path('reference.json').read_text())
failure = json.loads(Path('failure.json').read_text())
result = json.loads(Path('summary.json').read_text())
log = Path('rank_0.log').read_text()
start = ref['final_coarse_step']
mode = sys.argv[1] if len(sys.argv)>1 else 'half'
steps, cap = {'expansion': (8,.085), 'patchmc': (4,.085), 'patch': (4,.085), 'follow': (12,.085), 'sonic': (4,.085), 'minmod': (4,.085), 'half': (8,.0425)}[mode]
assert start == 276 and result['final_coarse_step'] == start+steps
assert result['completed_steps'] == steps
clock, = records(log, 'RAR_QUMOND_RESTART_CLOCK_V1', 3)
close(clock, [start, ref['final_time'], ref['proper_time']])
assert 'RAR_QUMOND_FFT_PRECOND_V1' in log and 'AGN checkpoint ledger restored' in log
assert set(re.findall(r'RAR_COMPOSITE_MODEL_V1\s+([TF])', log)) == {'T'}
close(result['timesteps'], [cap]*steps)
ends = records(log, 'RAR_QUMOND_EVOLVE_END_V1', 5)
match = 8 if mode=='half' else 4
close(ends[3*match//4-1, 2], failure['failed_start'])
close(ends[match-1, 2], failure['failed_end'])
for rank in range(16):
    text = Path(f'rank_{rank}.log').read_text()
    gen = re.findall(r'RAR_QUMOND_SOURCE_GENERATION_V1\s+(\d+)\s+(\S+)\s+(\d+)', text)
    assert int(gen[0][2]) == start
    updates = [(int(i), float(t), int(k)) for i, t, k in gen if i != k]
    close(updates, [[int(i), t, int(i)+1] for i, _, t, _, _ in ends])

before = inventory(log, 'before_native_return')
after = inventory(log, 'after_native_birth')
assert before[0, 24] == ref['stars'] and before[0, 32] == ref['sinks']
close(before[0, [3, 25, 28]], [ref['gas_mass'], ref['star_mass'], ref['sink_mass']], rtol=1e-9)
close(before[0, 20], ref['tracer'], rtol=1e-9)
if mode=='expansion':
    prior=json.loads(Path("minmod.json").read_text())
    close(ends[match-1,2], prior['final_time'])
    close(after[match-1,1], prior['final_scale_factor'])
    assert ends[-1,2]>failure['failed_end']
if mode=='follow':
    prior=json.loads(Path("minmod.json").read_text())
    close(ends[match-1,2], prior['final_time'])
    close(after[match-1,1], prior['final_scale_factor'])
    close(after[match-1,7], prior['final_gas_energy'], atol=0, rtol=1e-9)
    assert after[match-1,21]==prior['final_leaves']
    assert ends[-1,2]>failure['failed_end']
for ledger in (before, after):
    close(ledger[:, [3, 25, 28]].sum(axis=1), np.full(steps, ref['gas_mass']), rtol=1e-9)
assert after[-1, 24] == result['stars'] and after[-1, 32] == result['sinks']
levels = {i: {} for i in range(start, start+steps)}
for line in log.splitlines():
    if '[RAR_COOLING_LEVEL]' not in line:
        continue
    row = {k: float(v) for k, v in re.findall(r'(\w+)=\s*(\S+)', line)}
    step, lev = int(row['step']), int(row['level'])
    assert np.isfinite(list(row.values())).all() and row['nonfinite_cells'] == 0
    assert lev not in levels[step] and 8 <= lev <= 13
    close(row['aexp'], before[step-start, 1])
    assert row['leaf_updates'] >= row['heating_rhs_cells'] + row['cooling_rhs_cells'] >= 0
    levels[step][lev] = row
for i, rows in levels.items():
    assert sum(v['leaf_updates'] for v in rows.values()) == before[i-start, 21]
write('recovery.json', dict(mode=mode, status='short_test_only', endpoint=result['final_time'],
      failed_interval=[failure['failed_start'], failure['failed_end']], cooling=levels,
      limits='No saved endpoint. This comparison cannot certify convergence or determine the cause of the original failure.'))
