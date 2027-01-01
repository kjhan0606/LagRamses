"""Audit scheduled QUMOND restarts with the exact G451 binaries in a small live box."""
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g451_live_epoch_check import analyse, digest, path
from g451_population import transition, stellar_budget


def measure(root):
    data = analyse(root, 'b', None)
    report = digest(data)
    box = root/'b'
    for key, writer, reader in [('continuous', 'through', 'through'), ('restart', 'cut', 'resume')]:
        final = path(box/reader/'output_00002')
        audit = transition(path(box/writer/'output_00001'), final, 0, 4, box/reader,
                           continuous=writer == reader)
        data[key] = audit
        report[key] = stellar_budget(final, audit)
    (root/'comparison.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    for epoch in ('mid', 'end'):
        for k in ('gas', 'density', 'potential', 'acceleration', 'stars', 'sink_mass', 'time'):
            assert report[epoch][k]['scaled'] <= 1.e-7, (epoch, k, report[epoch][k])
    for key in ('before', 'after'):
        a, b = (data[arm][key] for arm in ('continuous', 'restart'))
        for field in ('step', 'star_sha256', 'sink_ids', 'cloud_count', 'sink_serial'):
            assert a[field] == b[field], (key, field)
        np.testing.assert_allclose(a['sink_mass'], b['sink_mass'], rtol=1.e-9, atol=0.)
    assert report['restart']['existing_stars'] > 0 and report['restart']['new_stars'] > 0
    assert report['restart']['stellar_mass_loss_msun'] > 0
    assert report['full']['agn_deposited'] > 0 and report['full']['total_returned_msun'] > 0
    for k in report['full']:
        if k != 'max_poisson_residual':
            np.testing.assert_allclose(report['full'][k], report['split'][k], rtol=1.e-8, atol=0.)
    return report


if __name__ == '__main__':
    assert __debug__
    results = {name:measure(Path(name)) for name in ('l13', 'fallback', 'l12')}
    Path('summary.json').write_text(json.dumps(results, indent=2, allow_nan=False)+'\n')
    for name, report in results.items():
        print(name, report['restart'], report['end']['acceleration'])
