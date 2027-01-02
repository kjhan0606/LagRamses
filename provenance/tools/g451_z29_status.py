"""Track the two original G451 outputs at z=29, including staged and completed jobs."""
import csv
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import re
import sys

from g451_l12_restart_status import JOBS, status

WRITERS = {
    'l': ('1923828', 'rar-g451-z29-l', 29, 32, 1020, .025,
          'f1573b68d4e5c1b5c2aa4b41953307fc70f9f6978e15d0181f26de53653f90f4'),
    'q': JOBS['q'],
}
KST = timezone(timedelta(hours=9))


def receipt(run, model, spec, *, number=None, cap=512):
    """Verify the writer's small records and the dump size without reading the hydro arrays."""
    job, _, z, ranks, start, initial, expected = spec
    if number is None:
        number = {39:5, 29:6}[z]
    prefix = f'output_{number:05d}/'
    info, data = prefix+f'info_{number:05d}.txt', prefix+f'data_{number:05d}.h5'

    def verify(table, paths):
        rows = (run/table).read_text().splitlines()
        digests = {}
        for path in paths:
            matches = [row[:64] for row in rows if row[64:] == '  '+path]
            if len(matches) != 1 or not re.fullmatch('[0-9a-f]{64}', matches[0]):
                raise ValueError('Missing or ambiguous receipt for '+path)
            if path != data and sha256((run/path).read_bytes()).hexdigest() != matches[0]:
                raise ValueError('Changed record '+path)
            digests[path] = matches[0]
        return digests

    verify('artifacts.sha256', ['policy.json', 'summary.json', 'checkpoint.sha256'])
    checksum = verify('checkpoint.sha256', [info, prefix+'COMPLETE', data])[data]
    p = json.loads((run/'policy.json').read_text())
    s = json.loads((run/'summary.json').read_text())
    h = dict(line.split('=', 1) for line in (run/info).read_text().splitlines()
             if '=' in line)
    h = {key.strip(): val.strip() for key, val in h.items()}
    if (sha256((run/'effective.nml').read_bytes()).hexdigest() != expected
            or p['model'] != model or s['model'] != model or p['output_number'] != number
            or p['hydro_transport'] != 'llf_sonic_minmod'
            or p['reader_ranks'] != ranks or int(h['ncpu']) != ranks
            or p['start_step'] != start or not isclose(p['start_aexp'], initial, rel_tol=1e-11)
            or not start < s['step'] == int(h['nstep_coarse']) <= p['nstepmax'] == start+cap
            or not all(isclose(a, 1/(1+z), rel_tol=1e-11)
                       for a in (s['aexp'], float(h['aexp']), p['scheduled_aout']))
            or (run/prefix/'COMPLETE').read_text().strip() != f'{number:05d}'
            or (run/data).is_symlink() or not (run/data).is_file()
            or s['checkpoint_bytes'] <= 0 or (run/data).stat().st_size != s['checkpoint_bytes']
            or not 0 <= s['active_stars'] <= s['cumulative_births'] or s['sinks'] < 0):
        raise ValueError(f'Inconsistent z={z} checkpoint for {job}')
    return dict(writer_sha256=checksum, **{k:s[k] for k in (
        'aexp', 'step', 'cumulative_births', 'active_stars', 'sinks',
        'peak_tagged_hydrogen_cm3', 'checkpoint_bytes')})


def paired_eta(legs):
    """A waiting, incomplete or failed leg cannot be assigned a finish time."""
    if len(legs) != 2:
        raise ValueError('Expected both models')
    if all(r.get('checkpoint') for r in legs):
        return dict(phase='both_writer_receipts_checked')
    for r in legs:
        if not r.get('checkpoint') and r.get('phase') != 'evolving':
            return dict(phase='no_joint_forecast')
    windows = {}
    for n in (4, 12):
        rates = [r['windows'].get(n) for r in legs if not r.get('checkpoint')]
        if any(not w or w['step_margin'] < 0 or w['minimum_wall_margin_s'] <= 0 for w in rates):
            continue
        windows[n] = [max(w['projected_epoch_kst'][i] for w in rates) for i in range(2)]
    if not windows:
        return dict(phase='no_joint_forecast')
    return dict(phase='projected_solver_arrival', projected_epoch_kst=windows)


def sample(base, bills, now):
    accounting = {row['JobIDRaw']: row for row in bills}
    if len(bills) != 2 or set(accounting) != {spec[0] for spec in WRITERS.values()}:
        raise ValueError('Expected exactly the two z=29 Slurm allocations')
    result = {}
    for model, spec in WRITERS.items():
        r = result[model] = status(base, model, accounting, now, jobs=WRITERS)
        if r.get('has_verified_marker'):
            r['checkpoint'] = receipt(base/f'g451_z29_{model}_{spec[0]}', model, spec)
    result['pair'] = paired_eta(list(result.values()))
    result['as_of'] = now.isoformat(timespec='seconds')
    result['scope'] = ('Solver times exclude output and verification. Checkpoint receipts use the writer '
                       'digests and file sizes. Counts refer to the entire box. G451 rotation and tagged '
                       'stars require the separate pair analysis 1924292.')
    return result


if __name__ == '__main__':
    base, table = map(Path, sys.argv[1:])
    with table.open() as stream:
        rows = list(csv.DictReader(stream, delimiter='|'))
    print(json.dumps(sample(base, rows, datetime.now(KST)), indent=2, allow_nan=False))
