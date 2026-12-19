"""Compare rank-local pre-cooling signs over the same number of Group 434 steps."""
from pathlib import Path
import json
import math
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g434_verified_epoch import alerts


def measure(log, steps, prefix=False):
    # Only the historical control has merged rank output. It is used for
    # the initial state and time grid, never for assigning alerts to steps.
    assert 'Run completed' in log
    assert 'IC/namelist omega_b consistent' in log
    assert 'FFTW3 CPU direct Poisson solver enabled' in log
    assert 'FFT direct solve DONE' in log and 'RAR_SINK_TREE_APPEND_REBUILD_V1' in log
    assert not re.search(r'failed to converge|did not converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:'
                         r'|Too many iterations in solve_cooling|ERROR in solve_cooling', log, re.I)
    main = re.findall(r'Main step=\s*(\d+)\s+mcons=\s*(\S+)\s+econs=\s*(\S+).*?\beint=\s*(\S+)', log)
    if prefix:
        main = main[:steps]
    assert [int(x[0]) for x in main] == list(range(1, steps+1))
    assert all(math.isfinite(float(v)) for x in main for v in x[1:])
    assert min(float(x[3]) for x in main) > 0 and max(abs(float(x[1])) for x in main) < 1e-9
    initial = log.split('RAR_GLOBAL_INVENTORY_V1before_agn', 1)[1].split()
    initial = list(map(float, initial[:21]))
    assert initial[0] == 0 and initial[2] == 18 and all(map(math.isfinite, initial))
    visits = {}
    for line in log.splitlines():
        if '[RAR_COOLING_LEVEL]' not in line:
            continue
        row = {k: float(v) for k, v in re.findall(r'(\w+)=\s*(\S+)', line)}
        step, level = int(row['step']), int(row['level'])
        if prefix and step >= steps:
            continue
        assert 0 <= step < steps and 8 <= level <= 13 and row['nonfinite_cells'] == 0
        assert all(map(math.isfinite, row.values())) and row['leaf_updates'] >= 0
        levels = visits.setdefault(step, {})
        assert level not in levels
        levels[level] = row
    scale = []
    for i in range(steps):
        levels = visits[i]
        assert set(range(8, 13)) <= levels.keys()
        a = levels[8]['aexp']
        assert all(row['aexp'] == a for row in levels.values())
        assert a > (scale[-1] if i else initial[1])
        scale.append(a)
    hits = alerts(log)['levels']
    return dict(initial=initial, aexp=scale, levels=hits, max_abs_mcons=max(abs(float(x[1])) for x in main),
                nonpositive_global_reports=len(re.findall(r'neg_cells=\s*(?:[1-9]|\*)', log)),
                final_reported_eint=float(main[-1][3]))


def check_start(x, ref):
    for a, b in zip(x['initial'], ref['initial'], strict=True):
        assert math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-20)


def compare(root, old):
    reference = measure(old, 8, prefix=True)
    reports = {}
    for mode in ('moncen', 'minmod'):
        logs = [(root / mode / f'rank_{i}.log').read_text() for i in range(8)]
        # Only rank 0 emits the global accounting. Concatenation loses
        # ordering, but preserves the rank-local Godunov totals.
        row = measure('\n'.join(logs), 8)
        check_start(row, reference)
        reports[mode] = row
    base, test = reports.values()
    assert all(math.isclose(a, b, rel_tol=1e-9) for a, b in zip(base['aexp'], reference['aexp'], strict=True))
    reports['relative_epoch_difference'] = test['aexp'][-1] / base['aexp'][-1] - 1
    if not base['levels']:
        status = 'control_did_not_reproduce'
    elif test['levels'] or test['nonpositive_global_reports']:
        status = 'minmod_failed'
    else:
        status = 'no_recorded_minmod_alert_in_eight_steps'
    reports['status'] = status
    reports['scope'] = 'Equal step counts with adaptive times. No production authorization or spatial localization.'
    return reports


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    historical = Path(sys.argv[1]).read_text()
    if len(sys.argv) == 3 and sys.argv[2] == 'test':
        ref = measure(historical, 8, prefix=True)
        assert ref['levels']['8']['reports'] == 78
        check_start(ref, ref)
        print('Original control, archived complete trajectory with eight-step clock', ref['aexp'])
    else:
        assert len(sys.argv) == 2
        print(json.dumps(compare(Path.cwd(), historical), allow_nan=False, indent=2))
