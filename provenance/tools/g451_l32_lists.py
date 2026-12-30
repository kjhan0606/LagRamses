"""Audit G451 timing trial 1896315 with the live particle lists at the AGN boundary."""
from pathlib import Path
import json
import re
import sys

import numpy as np

from check_qumond_cosmo_step import records
from g434_sink_tree_summary import read_files, summarize
from g451_scale import unpack
from zoom_resume import overlap

COUNT = 51_043_042
STEPS = np.arange(572, 576)


def particle_lists(n):
    root = Path(str(n))
    entries = read_files(root, n)
    assert set(entries) == {(i, stage) for i in range(1, 6) for stage in ('before', 'after')}
    summary, errors = summarize(entries, n)
    assert not errors, errors[:2]
    rows = []
    for key, row in sorted(summary.items()):
        assert row['count'] == COUNT
        assert row['categories'] == dict(cdm=COUNT, star=0, sink_cloud=0)
        rows.append({k: v for k, v in row.items() if k != 'domain_mismatch_details'})
    return rows


def merged(log, label):
    # Here the diagnostic follows the live lists instead of all levels.
    markers = re.findall(r'RAR_MERGED_AGN_INVENTORY_V1\s+' + label + r'\s+(\d+)', log)
    assert list(map(int, markers[:4])) == STEPS.tolist()
    data = records(re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*', 'RAR_GLOBAL_INVENTORY_V1', log),
                   'RAR_GLOBAL_INVENTORY_V1' + label, 33)[:4]
    np.testing.assert_array_equal(data[:, 0], STEPS)
    assert np.isfinite(data).all() and (data[:, 2] == 18).all()
    assert (data[:, 22] == COUNT).all() and (data[:, 23] > 0).all()
    assert not data[:, 24:].any()  # includes duplicate visits and invalid links
    return data


def main():
    assert not sys.flags.optimize
    trial = Path('trial')
    layout = json.loads((trial/'layout.json').read_text())
    a = (trial/'reference.txt').read_text()
    b = (trial/'rank_0.log').read_text()
    assert 'Run completed' in b and layout['model'] == 'l'
    evidence = json.loads((trial/'comparison.json').read_text())
    assert [(v['step'], v['column']) for v in evidence['inventory_violations']] == [(s, 29) for s in STEPS]
    report = dict(original_job=1896315, original_state='FAILED', eligible_for_production=False)
    report['overlap'] = overlap('l', Path('prior.log').read_text(), b, trial/'output_00003/data_00003.h5')
    agn = {}
    for label in ('before_agn', 'after_agn'):
        x, y = (merged(log, label) for log in (a, b))
        np.testing.assert_allclose(y, x, rtol=1e-7, atol=1e-25)
        np.testing.assert_array_equal(x[:, 21:23], y[:, 21:23])
        agn[label] = dict(original=x.tolist(), trial=y.tolist(),
                          max_relative_cdm_mass_change=float(max(abs(y[:,23]/x[:,23]-1))))
    report['merged'] = agn
    report['trees'] = {str(n): particle_lists(n) for n in (8, 32)}
    first, second = [[v['mass'] for v in rows] for rows in report['trees'].values()]
    np.testing.assert_allclose(first, second, rtol=1e-7, atol=0)
    x, y = unpack(a, layout, True), unpack(b, layout, False)
    gas, new = (np.array(item['gas']) for item in (x, y))
    # Record the full failed comparison. The diagnostic at nvar+9 counts
    # visits to particles already seen by the all-level walk after cooling.
    diff = np.argwhere(~np.isclose(new, gas, rtol=1e-7, atol=1e-25))
    np.testing.assert_array_equal(diff, [[j, 29] for j in range(4)])
    for v in (gas, new):
        assert (v[:,22] == COUNT).all() and not v[:,30:].any()
    report['after_cooling'] = dict(differences=diff.tolist(), repeat_visits=[gas[:,29].tolist(), new[:,29].tolist()])
    report['cost'] = [d['cost'] for d in (x, y)]
    report['core_hour_ratio'] = y['cost']['core_hours']/x['cost']['core_hours']
    report['throughput_ratio'] = y['cost']['ln_a_per_hour']/x['cost']['ln_a_per_hour']
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
