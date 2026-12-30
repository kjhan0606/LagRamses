"""Audit four synchronized pre-stellar QUMOND steps on the original G451 mesh."""
from decimal import Decimal, localcontext
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np

from check_qumond_cosmo_step import records
from g451_scale import cost
from g451_wide import STEP, TAGS, difference


def write(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


def read(path):
    return json.loads(Path(path).read_text())


def sums(root, ranks, steps):
    """Sum the 19 fluid integrals before and after mass return in rank order."""
    keys = [(step, tag) for step in steps for tag in TAGS[:2]]
    totals = {k: [Decimal(0)]*19 for k in keys}
    with localcontext() as ctx:
        ctx.prec = 64
        for rank in range(ranks):
            lines = (root/f'rank_{rank}.log').read_text().split('RAR_RETURN_WIDE_V1')[1:]
            assert len(lines) == len(keys)
            for (step, tag), line in zip(keys, lines, strict=True):
                row = line.splitlines()[0].split()
                assert len(row) == 22 and row[:3] == [tag, str(rank+1), str(step)]
                for i, x in enumerate(row[3:]):
                    value = Decimal(x.replace('D', 'E'))
                    assert value.is_finite()
                    totals[step, tag][i] += value
    for step in steps:
        # No star is present. A change here would invalidate this diagnostic.
        assert totals[step, TAGS[0]] == totals[step, TAGS[1]]
    return [list(map(str, totals[step, TAGS[0]])) for step in steps]


def history(root, ranks, count):
    assert ranks in (16, 64) and count in (1, 4)
    steps = list(range(STEP, STEP+count))
    text = (root/'rank_0.log').read_text()
    assert 'Run completed' in text and 'STELLAR_SOURCE_RESTART_IDENTITY_PASS' in text
    assert 'RAR_QUMOND_FFT_PRECOND_V1' in text and 'HDF5 particle restore done.' in text
    if ranks == 64:
        np.testing.assert_array_equal(records(text, 'RAR_QUMOND_REPARTITION_V1', 2), [[16, 64]])
        assert 'Variable-ncpu restart block done, entering time step' in text
    else:
        assert 'HDF5: streaming restore with saved Hilbert ownership' in text
        assert 'RAR_QUMOND_REPARTITION_V1' not in text
    saved = records(text, 'RAR_QUMOND_RESTART_CLOCK_V1', 3)
    with h5py.File(root/'output_00004/data_00004.h5', 'r') as f:
        h = f['header'].attrs
        assert h['ncpu'].item() == 16 and h['nstep_coarse'].item() == STEP
        np.testing.assert_allclose(saved, [[STEP, h['time'].item(), h['qumond_proper_time'].item()]],
                                   rtol=1.e-13, atol=1.e-12)
    times = [float(v) for v in re.findall(r'Time elapsed since last coarse step:\s+(\S+)', text)]
    wall = [float(v) for v in re.findall(r'Total running time:\s+(\S+)\s+s', text)]
    assert len(times) == len(wall) == count and min(times) > 0 and wall[0] >= times[0]
    np.testing.assert_allclose(np.diff(wall), times[1:], rtol=0, atol=.03)
    clocks = records(text, 'RAR_QUMOND_EVOLVE_END_V1', 5)
    np.testing.assert_array_equal(clocks[:, 0], steps)
    np.testing.assert_allclose(clocks[:, 1], np.r_[saved[0, 1], clocks[:-1, 2]], rtol=0, atol=1.e-11)
    np.testing.assert_allclose(clocks[:, 2]-clocks[:, 1], .0425, rtol=0, atol=1.e-11)
    np.testing.assert_allclose(clocks[:, 3], .0425, rtol=0, atol=1.e-12)
    fields = records(text, 'RAR_QUMOND_PUBLICATION_V1', 10)
    changes = records(text, 'RAR_QUMOND_MPI_REGRID_V1', 4)
    np.testing.assert_array_equal(changes[:, 0], steps)
    np.testing.assert_allclose(changes[:, 1], clocks[:, 2], rtol=0, atol=1.e-11)
    np.testing.assert_array_equal(changes[:, 2], np.r_[48559365, changes[:-1, 3]])
    np.testing.assert_array_equal(fields[:, 0], np.r_[STEP, np.repeat(steps, 3)])
    np.testing.assert_allclose(fields[:, 1], np.r_[saved[0, 1], np.repeat(clocks[:, 2], 3)], rtol=0, atol=1.e-11)
    np.testing.assert_array_equal(fields[:, 2], np.r_[48559365, changes[:, [2, 3, 3]].ravel()])
    assert np.max(abs(fields[:, 5:7])) <= 1.e-9 and np.max(abs(fields[:, 7])) <= 1.e-12
    assert np.all(fields[:, 9] > 0)
    lines = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*', 'RAR_GLOBAL_INVENTORY_V1', text)
    native = {}
    for tag in TAGS:
        gas = records(lines, 'RAR_GLOBAL_INVENTORY_V1'+tag, 34)
        np.testing.assert_array_equal(gas[:, 0], steps)
        np.testing.assert_array_equal(gas[:, 22], changes[:, 3])
        assert np.all(gas[:, 2] == 19) and np.all(gas[:, [3, 7, 21]] > 0) and not gas[:, 23:].any()
        assert np.all(np.diff(gas[:, 1]) > 0)
        native[tag] = gas.tolist()
    wide = sums(root, ranks, steps)
    for w, row in zip(wide, native[TAGS[0]], strict=True):
        # Guard against mixups between the high precision records and the actual run.
        assert set(difference(w, row[3:22])['failed_fields']) <= {2, 3, 4}
    result = dict(ranks=ranks, steps=steps, seconds=times, elapsed_s=wall[-1], fields=fields.tolist(),
                  clocks=clocks.tolist(), regrids=changes.tolist(), native=native, wide=wide,
                  peak_residual=float(np.max(abs(fields[:, 5:7]))))
    if count == 4:
        result['cost'] = cost(gas, times, wall[-1], ranks)
        result['mean_after_first_s'] = sum(times[1:])/3.
    return result


def compare(a, b):
    assert a['steps'] == b['steps']
    np.testing.assert_allclose(a['clocks'], b['clocks'], rtol=1.e-10, atol=1.e-14)
    np.testing.assert_allclose(a['regrids'], b['regrids'], rtol=0, atol=1.e-11)
    x, y = (np.array(run['fields']) for run in (a, b))
    np.testing.assert_array_equal(x[:, [0, 2]], y[:, [0, 2]])
    np.testing.assert_allclose(x[:, 1], y[:, 1], atol=1.e-11, rtol=0)
    rms_change = float(np.max(abs(y[:, 9]/x[:, 9]-1)))
    report = dict(max_rms_amplitude_change=rms_change, wide=[], native={})
    for tag in TAGS:
        rows = []
        for x, y in zip(a['native'][tag], b['native'][tag], strict=True):
            np.testing.assert_allclose(x[:3], y[:3], rtol=1.e-11, atol=0)
            np.testing.assert_array_equal(x[22:], y[22:])
            rows.append(difference(x[3:22], y[3:22]))
        report['native'][tag] = rows
    for x, y in zip(a['wide'], b['wide'], strict=True):
        report['wide'].append(difference(x, y))
    for key, rows in [('wide', report['wide']), ('ordinary', report['native'][TAGS[0]])]:
        report[key+'_max_momentum_rel'] = max(max(r['momentum_relative']) for r in rows)
        report[key+'_max_momentum_abs'] = max(max(r['momentum_absolute']) for r in rows)
    report['ordinary_all_passed'] = all(not r['failed_fields'] for rows in report['native'].values() for r in rows)
    if len(a['steps']) == 4:
        report.update(rate_ratio=b['cost']['ln_a_per_hour']/a['cost']['ln_a_per_hour'],
                      core_hours_ratio=b['cost']['core_hours']/a['cost']['core_hours'],
                      elapsed_ratio=a['elapsed_s']/b['elapsed_s'])
    return report


def verify(report):
    assert report['max_rms_amplitude_change'] <= 1.e-7
    assert all(not row['failed_fields'] for row in report['wide'])
    assert all(set(row['failed_fields']) <= {2, 3, 4} for rows in report['native'].values() for row in rows)


def main(mode):
    assert not sys.flags.optimize and mode in ('control', 'paired', 'single16', 'single64')
    count = 1 if mode == 'control' else 4
    ranks = [16, 64] if mode in ('control', 'paired') else [int(mode[-2:])]
    results = []
    for n in ranks:
        result = history(Path(str(n)), n, count)
        write(f'history{n}.json', result)
        prior = read(f'prior{n}.json')
        assert prior['ranks'] == n
        np.testing.assert_allclose(np.array(result['wide'][0], float), np.array(prior['wide'], float),
                                   rtol=1.e-7, atol=1.e-25)
        np.testing.assert_allclose(np.array(result['fields'])[:4, 9],
                                   np.array(prior['fields'])[:, 9], rtol=1.e-7, atol=0)
        results.append(result)
    if len(results) == 2:
        comparison = compare(*results)
        write('history.json', comparison)
        verify(comparison)


if __name__ == '__main__':
    main(sys.argv[1])
