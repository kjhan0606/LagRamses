"""Reconcile stellar proper times in the nine saved QUMOND restart controls."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_population import births, snapshot, stellar_budget, transition
from ramses_snapshot_units import physical_units


def target(arm, number):
    return arm / f'output_{number:05d}' / f'data_{number:05d}.h5'


def ages(path, stars):
    with h5py.File(path) as f:
        h = f['header'].attrs
        now, a, width, h0 = (h[k].item() for k in ('qumond_proper_time', 'aexp', 'boxlen_ini', 'h0'))
    units = physical_units(path, a, width, h0)
    assert path.with_name('info_' + path.stem[-5:] + '.txt').is_file()
    factor = units.time_seconds / (a**2 * 365.25 * 86400. * 1.e6)
    values = (now - stars['proper']) * factor
    assert len(values) and np.isfinite(values).all() and (values >= 0.).all()
    remaining = values - stars['feedback_age'] * factor
    assert np.isfinite(remaining).all() and (remaining >= 0.).all()
    return dict(stars=len(values), proper_time_code=now, myr_per_unit=factor,
                maximum_unprocessed_age_myr=float(remaining.max()),
                positive_feedback_ages=int((stars['feedback_age'] > 0.).sum()),
                youngest_myr=float(values.min()), oldest_myr=float(values.max()),
                birth_mass_weighted_age_myr=float(np.average(values, weights=stars['initial'])))


def check(spec):
    src, arm = spec
    control = src / ('l13' if arm == 'fallback' else arm) / 'b'
    # All restarts read their cut output. Also use the continuous trajectory
    # from the same writer as an independent control for its two epochs.
    results = {}
    for mode in ('continuous', 'restart'):
        writer = control / ('through' if mode == 'continuous' else 'cut')
        reader = writer if mode == 'continuous' else src / arm / 'b' / 'resume'
        first, last = target(writer, 1), target(reader, 2)
        before, old = snapshot(first, 0, 4)
        after, final = snapshot(last, 0, 4)
        assert before['step'] == 4 and after['step'] == 8
        # The continuous logs extend past the first output, through step eight.
        initial = births(writer, 4, 0, 8 if mode == 'continuous' else 4, False)
        expected = final if mode == 'continuous' else old
        assert sorted(initial) == expected['id'].tolist()
        np.testing.assert_array_equal(old['proper'], [initial[k][1] for k in old['id']])
        audit = transition(first, last, 0, 4, reader, continuous=mode == 'continuous')
        assert audit['before'] == before and audit['after'] == after and audit['new_stars'] > 0
        start, end = ages(first, old), ages(last, final)
        assert end['proper_time_code'] > start['proper_time_code']
        np.testing.assert_allclose(start['myr_per_unit'], end['myr_per_unit'], rtol=1.e-12, atol=0.)
        span = stellar_budget(last, audit)['active_star_birth_span_myr']
        np.testing.assert_allclose(span, end['oldest_myr'] - end['youngest_myr'], rtol=1.e-12, atol=1.e-12)
        results[mode] = dict(first=start, last=end, new_stars=audit['new_stars'], span_myr=span,
                             advanced_old=audit['advanced_old_stars'], advanced_new=audit['advanced_new_stars'],
                             first_feedback_digest=before['feedback_age_sha256'],
                             last_feedback_digest=after['feedback_age_sha256'],
                             first_digest=before['proper_birth_sha256'], last_digest=after['proper_birth_sha256'])
    assert results['continuous'] == results['restart'], results
    return arm, results


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Requires unoptimized Python')
    root = Path(sys.argv[1])
    with ProcessPoolExecutor(max_workers=3) as pool:
        result = dict(pool.map(check, [(root, name) for name in ('l12', 'l13', 'fallback')]))
    with open('clocks.json', 'x') as stream:
        json.dump(result, stream, allow_nan=False, indent=2)
        print(file=stream)
