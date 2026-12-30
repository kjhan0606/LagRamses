"""Explain the original step 480-483 inventory failure without rerunning the solver."""
from pathlib import Path
import re

import h5py
import numpy as np

from check_qumond_cosmo_step import records
from g451_q4_cells import match
from g451_scale import read, write


def read_rows(text, label, length):
    raw = records(text, label, length)
    raw = raw[(raw[:, 0] >= 480) & (raw[:, 0] < 484)]
    np.testing.assert_array_equal(raw[:, 0], np.arange(480, 484))
    assert np.isfinite(raw).all()
    return raw


def compare_sums(x, y):
    # Code columns 4, 5 and 6 in the full record are the Cartesian momenta.
    delta = abs(y-x)
    failures = ~np.isclose(y, x, rtol=1e-7, atol=1e-25)
    assert not failures[:, [0, 4]].any()
    rel = delta[:, 1:4]/abs(x[:, 1:4])
    return dict(failed_components=int(failures.sum()), peak_relative=float(rel.max()),
                peak_absolute=float(delta[:, 1:4].max()), relative_by_step=rel.tolist(),
                peak_over_energy_scale=float((np.linalg.norm(delta[:, 1:4], axis=1)/
                                              np.sqrt(2*x[:, 0]*x[:, 4])).max()))


def inventory(path, reference):
    text = (path/'rank_0.log').read_text()
    assert 'Run completed' in text
    assert 'RAR_RETURN_WIDE_V1' not in text
    text = re.sub(r'(RAR_(?:GLOBAL|NATIVE_SINK)_INVENTORY_V1)\s*', r'\1', text)

    def global_rows(label):
        return read_rows(text, 'RAR_GLOBAL_INVENTORY_V1'+label, 34)

    final = global_rows('after_native_birth')
    np.testing.assert_array_equal(final, reference['gas'])
    assert (final[:, 2] == 19).all() and not final[:, 23:].any()
    changes = {}
    for phase in ('before_native_return', 'after_native_return', 'before_native_seed',
                  'after_native_seed', 'before_native_birth'):
        # The comparison that stopped the job uses the post-birth inventory.
        # Report any intervening changes instead of assuming exact identity.
        earlier = global_rows(phase)[:, 3:7]
        delta = abs(earlier-final[:, 3:7])
        changes[phase] = dict(max_absolute=float(delta.max()),
                              max_relative=float((delta/abs(final[:, 3:7])).max()))
        np.testing.assert_allclose(earlier, final[:, 3:7], rtol=1.e-7, atol=1.e-25)
    left = global_rows('after_native_return')[:, 3:8]
    np.testing.assert_array_equal(left, global_rows('before_native_seed')[:, 3:8])
    center = read_rows(text, 'RAR_NATIVE_SINK_INVENTORY_V1before_creation', 13)
    assert not center[:, 2].any() and not center[:, 8:].any()
    np.testing.assert_allclose(center[:, 1], np.array(reference['clocks'])[:, 2], atol=1.e-11, rtol=0)
    return final, left, center[:, 3:8], changes


def cancellation(file):
    # Evaluate the conditioning of each total directly on the common input.
    assert np.finfo(np.longdouble).nmant >= 63
    total = np.zeros(3, dtype=np.longdouble)
    unsigned = np.zeros_like(total)
    count = 0
    for lev in range(8, 21):
        name = f'level_{lev}'
        if name not in file['amr']:
            continue
        flags = file['amr'][name]['son_flag']
        vol = 2.**(-3*lev)
        for start in range(0, len(flags), 262144):
            sl = slice(start, start+262144)
            leaf = flags[sl] == 0
            count += int(leaf.sum())
            for j in range(3):
                values = file['hydro'][name][f'uold_{j+2}'][sl][leaf]
                total[j] += values.sum(dtype=np.longdouble)*vol
                unsigned[j] += abs(values).sum(dtype=np.longdouble)*vol
    assert np.isfinite(total).all() and np.all(unsigned > abs(total)) and np.all(total != 0)
    return dict(leaves=count, net=total.astype(float).tolist(), absolute=unsigned.astype(float).tolist(),
                ratio=(unsigned/abs(total)).astype(float).tolist())


def audit_logs(ranks):
    old, new = Path('reference'), Path('trial')
    result = read('comparison.json')
    assert ranks in (64, 128) and result['ranks'] == [16, ranks] and result['start'] == 480
    x, a, b, phases16 = inventory(old, read('baseline.json'))
    y, c, d, phases = inventory(new, read('trial.json'))
    mask = ~np.isclose(y, x, rtol=1e-7, atol=1e-25)
    rows, cols = np.where(mask)
    assert set(cols) <= {4, 5, 6}, 'non-momentum mismatch in the gas update'
    if ranks == 64:
        assert len(rows) == 10 and set(cols) == {4, 5, 6}
    assert result['inventory_violations'] == [
        dict(step=int(i+480), column=int(k), original=x[i,k], value=y[i,k])
        for i,k in zip(rows,cols,strict=True)]
    measured = compare_sums(x[:, 3:8], y[:, 3:8])
    np.testing.assert_allclose(measured['peak_over_energy_scale'],
                               result['peak_momentum_error_over_energy_scale'], rtol=1.e-12, atol=0)
    audit = dict(steps=[480, 481, 482, 483], original_criterion=dict(rtol=1.e-7, atol=1.e-25),
                 passed=not len(rows), original=measured, before_seeding=compare_sums(a,c),
                 phases_vs_final_16=phases16)
    audit[f'phases_vs_final_{ranks}'] = phases
    audit['same_state_16'] = compare_sums(a,b)
    audit[f'same_state_{ranks}'] = compare_sums(c,d)
    audit[f'sink_sums_16_vs_{ranks}'] = compare_sums(b,d)
    write('inventory.json', audit)
    return audit


def compare_first_update(parent, resumed):
    """Apply the tolerance in the order used by the submitted zoom_resume.py."""
    assert parent.shape == resumed.shape == (34,)
    assert np.isfinite([parent, resumed]).all()
    np.testing.assert_array_equal(parent[[0, 2, 22]], resumed[[0, 2, 22]])
    assert parent[0] == 480 and parent[2] == 19 and parent[22] > 0
    assert not parent[23:].any() and not resumed[23:].any()
    np.testing.assert_allclose(parent[1], resumed[1], rtol=1.e-11, atol=0)
    failed = np.flatnonzero(~np.isclose(parent, resumed, rtol=1.e-7, atol=1.e-25))
    assert set(failed) <= {4, 5, 6}, 'non-momentum mismatch in the first update'
    delta = abs(parent[4:7]-resumed[4:7])
    return dict(passed=not failed.size, failed_columns=failed.tolist(),
                abs_momentum_delta=delta.tolist(), parent=parent.tolist(), resumed=resumed.tolist())


def audit_restart(ranks):
    from zoom_resume import field_overlap

    old, new = (Path(name, 'rank_0.log').read_text() for name in ('parent', 'trial'))
    rows = []
    for log in (old, new):
        text = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*', 'RAR_GLOBAL_INVENTORY_V1', log)
        data = records(text, 'RAR_GLOBAL_INVENTORY_V1before_native_return', 34)
        row, = data[data[:,0] == 480]
        rows.append(row)
    result = compare_first_update(*rows)
    with h5py.File('trial/output_00003/data_00003.h5') as f:
        h = f['header'].attrs
        assert h['ncpu'].item() == ranks
        assert h['nstep_coarse'].item() == h['qumond_source_generation'].item() == 480
        np.testing.assert_allclose(records(new, 'RAR_QUMOND_RESTART_CLOCK_V1', 3),
                                   [[480, h['time'].item(), h['qumond_proper_time'].item()]],
                                   rtol=1.e-13, atol=1.e-12)
        result['force'] = field_overlap(old, new, 480, h['time'].item(), stopped=False)
        assert result['force']['leaves'] == 48_499_508
    write('first_update.json', result)
    return result


def audit_input(old, new, ranks):
    data = 'output_00003/data_00003.h5'
    with h5py.File(old/data) as f, h5py.File(new/data) as g:
        cells = match(f, g, 480, (16, ranks))
        assert cells['max_field_scaled'] == 0
        for kind in ('acceleration', 'velocity'):
            for r in cells[kind].values():
                assert r['max_scaled'] == r['relative_l2'] == 0
        inputs = [cancellation(source) for source in (f, g)]
    assert inputs[0]['leaves'] == inputs[1]['leaves'] == cells['velocity']['all']['cells'] == 48499508
    for key in ('net', 'absolute'):
        np.testing.assert_allclose(inputs[0][key], inputs[1][key], rtol=1.e-10, atol=0)
    write('cells.json', cells)
    write('conditioning.json', dict(original=inputs[0], reordered=inputs[1]))


def main():
    audit_logs(64)
    audit_input(Path('reference'), Path('trial'), 64)


if __name__ == '__main__':
    assert __debug__
    main()
