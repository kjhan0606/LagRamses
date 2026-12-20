"""Read only. Record a synchronized Group 434 epoch, never authorize a launch."""
import json
import math
from pathlib import Path
import re
import sys

import h5py
import numpy as np


def endpoint(path):
    """Check the recorded state separately from intermediate Godunov alerts."""
    with h5py.File(path) as f:
        out = dict(aexp=float(f['header'].attrs['aexp'].item()), leaves=0,
                   nonpositive=0, min_energy_density_code=math.inf)
        volume = 0.
        for level in range(8, 14):
            key = f'level_{level}'
            if key not in f['amr']:
                assert key not in f['hydro']
                continue
            flags = f['amr'][key]['son_flag']
            fields = [f['hydro'][key][f'uold_{k}'] for k in range(1, 6)]
            assert all(d.shape == flags.shape for d in fields)
            for i in range(0, len(flags), 131072):
                slab = slice(i, i + 131072)
                son = flags[slab]
                assert np.isin(son, [0, 1]).all()
                if np.all(son):
                    continue
                u = np.array([d[slab][son == 0] for d in fields], dtype=np.float64)
                assert np.isfinite(u).all() and u[0].min() > 0
                e = u[4] - 0.5 * (u[1:4]**2).sum(axis=0) / u[0]
                assert np.isfinite(e).all()
                out['leaves'] += e.size
                out['nonpositive'] += int(np.count_nonzero(e <= 0))
                out['min_energy_density_code'] = min(out['min_energy_density_code'], float(e.min()))
                volume += e.size * 8.**(-level)
        assert volume == 1
        return out


def read(path):
    return json.loads(path.read_text())


def save(name, obj):
    Path(name).write_text(json.dumps(obj, indent=2, allow_nan=False) + '\n')


def alerts(log):
    # Rank-local reports can arrive out of order in the merged MPI log.
    hits = {}
    preceding = None
    first = None
    for line in log.splitlines():
        step = re.match(r'\s*Fine step=\s*(\d+)', line)
        if step:
            preceding = int(step[1])
        if 'godunov+sync lev=' not in line:
            continue
        match = re.search(r'rank=\s*(\d+) godunov\+sync lev=\s*(\d+) eint_min=\s*(\S+) neg=\s*(\d+|\*+)\s', line)
        if not match:
            raise ValueError(line)
        rank, level, value, neg = match.groups()
        value = float(value)
        assert math.isfinite(value) and value < 0 and 1 <= int(rank) <= 8 and 8 <= int(level) <= 13
        if first is None:
            first = dict(preceding_fine_step_in_log=preceding, report=line.strip())
        row = hits.setdefault(level, dict(reports=0, negative_leaf_visits_lower_bound=0,
                                          overflow_reports=0, minimum_energy_density_code=0.))
        row['reports'] += 1
        if neg == '******':  # I6
            row['overflow_reports'] += 1
            neg = '1000000'
        assert int(neg) > 0
        row['negative_leaf_visits_lower_bound'] += int(neg)
        row['minimum_energy_density_code'] = min(row['minimum_energy_density_code'], value)
    return dict(first_in_log=first, levels=hits, scope='Repeated leaf visits. MPI log order is not a step identifier.')


def select(result, start, limit, summary, marker):
    items = result['snapshots']
    status = result['status']
    assert status in ('segment', 'target') and marker == f'G434_PILOT_{status.upper()}_VERIFIED'
    assert 1 <= len(items) <= 2 and start['index'] in (6, 7)
    step, a = start['final_coarse_step'], start['final_scale_factor']
    for i, item in enumerate(items, 1):
        assert item['index'] == start['index'] + i and item['first'] == start['final_coarse_step']
        assert step < item['last'] <= limit and 0.015 < a < .020 and a < item['aexp'] <= .0202
        assert item['thermal_visits_checked'] is True and item['minimum_endpoint_eint'] > 0
        step, a = item['last'], item['aexp']
        assert item['target_reached'] is (a >= .020)
    assert (status == 'target') == (a >= .020)
    assert a >= .020 or step == limit
    assert step == summary['final_coarse_step'] and a == summary['final_scale_factor']
    return items[-1]


def epoch(root, index, step, scale, manifest, record=None):
    tag = f'{index:05d}'
    folder = root / f'output_{tag}'
    data = folder / f'data_{tag}.h5'
    assert not folder.is_symlink() and not data.is_symlink()
    assert (folder / 'COMPLETE').read_text().strip() == tag
    name = str(data if record else data.relative_to(root))
    digest, = [line[:64] for line in manifest.splitlines() if line[64:] == '  ' + name]
    assert re.fullmatch('[0-9a-f]{64}', digest)
    if record:
        assert record['file'] == name and record['sha256'] == digest and record['bytes'] == data.stat().st_size
    with h5py.File(data) as f:
        attrs = f['header'].attrs
        for key, expected in dict(ncpu=16, qumond_sync_schema=2, nstep_coarse=step,
                                  qumond_source_generation=step, qumond_previous_step=step-1).items():
            assert attrs[key].item() == expected, key
        a = float(attrs['aexp'].item())
    info = (folder / f'info_{tag}.txt').read_text()
    n, = re.findall(r'^nstep_coarse\s*=\s*(\d+)', info, re.M)
    text, = re.findall(r'^aexp\s*=\s*(\S+)', info, re.M)
    assert int(n) == step and math.isclose(float(text), a, rel_tol=1e-12)
    assert math.isclose(scale, a, rel_tol=1e-12) and (scale >= .020) == (a >= .020)
    return dict(file=str(data), sha256=digest, step=step, aexp=a, redshift=1/a-1,
                target_reached=a >= .020, lcdm_launch_allowed=False,
                restriction='Group 434 pilot only. LCDM 1767882 failed the pre-cooling check.')


def test_selection():
    start = dict(index=6, final_coarse_step=275, final_scale_factor=.0182)
    def snap(i, step, a):
        return dict(index=i, first=275, last=step, aexp=a, target_reached=a >= .020,
                    thermal_visits_checked=True, minimum_endpoint_eint=1e-12)
    early, end = snap(7, 292, .019), snap(8, 312, .02001)

    def check(items, status='target', final=end, limit=320):
        return select(dict(snapshots=items, status=status), start, limit,
                      dict(final_coarse_step=final['last'], final_scale_factor=final['aexp']),
                      f'G434_PILOT_{status.upper()}_VERIFIED')

    assert check([early, end]) == end and check([early], 'segment', early, 292) == early
    cases = [([early],), ([end],), ([early, end], 'candidate_requires_restart_test'),
             ([early], 'segment', early), ([early, end], 'target', early),
             ([early, dict(end, thermal_visits_checked=False)],),
             ([early, dict(end, minimum_endpoint_eint=-1.)],)]
    for args in cases:
        try:
            check(*args)
        except AssertionError:
            continue
        raise ValueError(args)
    return len(cases)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require assertions')
    mode, root, audit = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    summary = read(audit / 'summary.json')
    manifest = (audit / 'checkpoint.sha256').read_text()
    if mode == 'archive':
        log = Path('lcdm.log').read_text()
        counts = alerts(log)
        assert counts['levels'] and 'Run completed' in log
        assert summary['final_coarse_step'] == 195
        report = epoch(root, 5, 195, summary['final_scale_factor'], manifest)
        assert math.isclose(read(Path('lcdm.json'))['aexp'], report['aexp'], rel_tol=1e-12)
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(2) as pool:
            lcdm, qumond = pool.map(endpoint, ['lcdm.h5', report['file']])
        for state in (lcdm, qumond):
            assert math.isclose(state['aexp'], report['aexp'], rel_tol=1e-12)
        assert qumond['leaves'] == summary['final_leaves']
        counts.update(lcdm_endpoint=lcdm, qumond_endpoint=qumond)
        save('thermal.json', counts)
        report.update(status='historical_control', rejected_selection_cases=test_selection())
    else:
        assert mode == 'resume' and (root / 'launch_status').read_text().strip() == 'SRUN_EXIT_ZERO'
        result = read(audit / 'result.json')
        last = select(result, read(root / 'reference.json'), read(root / 'timing.json')['max_step'],
                      summary, (audit / 'COMPLETE').read_text().strip())
        report = epoch(root, last['index'], last['last'], last['aexp'], manifest, last)
        report.update(status=result['status'])
    save('epoch.json', report)
