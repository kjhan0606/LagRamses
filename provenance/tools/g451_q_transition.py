"""Audit scheduled QUMOND restarts with the exact G451 binaries in a small live box."""
import json
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g451_live_epoch_check import analyse, digest, path
from g451_population import transition, stellar_budget, snapshot


def birth_comparison(box):
    """Measure new birth abundances separately from the stored stellar population."""
    _, old = snapshot(path(box/'cut'/'output_00001'), 0, 4)
    a, b = (snapshot(path(box/arm/'output_00002'), 0, 4)[1] for arm in ('through', 'resume'))
    for field in ('id', 'formed', 'initial', 'mass', 'proper', 'feedback_age'):
        np.testing.assert_array_equal(a[field], b[field])
    saved = np.isin(a['id'], old['id'])
    np.testing.assert_array_equal(a['id'][saved], old['id'])
    for row in (a, b):
        np.testing.assert_array_equal(row['metallicity'][saved], old['metallicity'])
    x, y = a['metallicity'][~saved], b['metallicity'][~saved]
    delta = np.abs(x-y)
    ulps = delta/np.spacing(x)
    return dict(saved_identical=int(saved.sum()), new=len(x), changed=int(np.count_nonzero(delta)),
                maximum_absolute=float(delta.max()), maximum_ulps=float(ulps.max()),
                changed_ids=a['id'][~saved][delta != 0].tolist())


def reference_metrics(text):
    """Restore only the two integer cloud keys that JSON encodes as strings."""
    original = json.loads(text)
    for epoch in ("mid", "end"):
        clouds = original[epoch]["clouds"]
        if set(clouds) != {"-1", "-2"}:
            raise ValueError("Expected two sink cloud groups in the reference calculation")
        original[epoch]["clouds"] = {int(key): value for key, value in clouds.items()}
    return original


def measure(root):
    data = analyse(root, 'b', None)
    report = digest(data)
    legacy = reference_metrics(Path('reference.json').read_text())
    report['matches_original_metrics'] = data == legacy
    box = root/'b'
    for key, writer, reader in [('continuous', 'through', 'through'), ('restart', 'cut', 'resume')]:
        final = path(box/reader/'output_00002')
        audit = transition(path(box/writer/'output_00001'), final, 0, 4, box/reader,
                           continuous=writer == reader)
        data[key] = audit
        report[key] = stellar_budget(final, audit)
    report['birth_metallicity'] = birth_comparison(box)
    report['exact_final_stellar_digest'] = (data['continuous']['after']['star_sha256']
                                             == data['restart']['after']['star_sha256'])
    (root/'comparison.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    (root/'diagnostic.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    # Use the independently archived same-binary differences as a fixed reference.
    # A changed solver must reproduce every comparison metric, including roundoff.
    assert report['matches_original_metrics']
    for epoch in ('mid', 'end'):
        for k in ('gas', 'density', 'potential', 'acceleration', 'stars', 'sink_mass', 'time'):
            assert report[epoch][k]['scaled'] <= 1.e-7, (epoch, k, report[epoch][k])
    for key in ('before', 'after'):
        a, b = (data[arm][key] for arm in ('continuous', 'restart'))
        if key == 'before':
            assert a['star_sha256'] == b['star_sha256']
        for field in ('step', 'sink_ids', 'cloud_count', 'sink_serial', 'proper_birth_sha256', 'feedback_age_sha256'):
            assert a[field] == b[field], (key, field)
        np.testing.assert_allclose(a['sink_mass'], b['sink_mass'], rtol=1.e-9, atol=0.)
    for key in ('advanced_old_stars', 'advanced_new_stars'):
        assert data['continuous'][key] == data['restart'][key], key
        report[key] = data['restart'][key]
    assert report['restart']['existing_stars'] > 0 and report['restart']['new_stars'] > 0
    assert report['restart']['stellar_mass_loss_msun'] > 0
    assert report['full']['agn_deposited'] > 0 and report['full']['total_returned_msun'] > 0
    for k in report['full']:
        if k != 'max_poisson_residual':
            np.testing.assert_allclose(report['full'][k], report['split'][k], rtol=1.e-8, atol=0.)
    return report


if __name__ == '__main__':
    if not __debug__ or sys.argv[1:] not in ([], ['--parallel']):
        raise SystemExit('Use unoptimized Python and optionally --parallel')
    names = ('l13', 'fallback', 'l12')
    if sys.argv[1:]:
        # Each worker opens its own HDF5 inputs and writes only in its own
        # directory. The fallback shares the read-only L13 cut and control.
        with ProcessPoolExecutor(max_workers=len(names), mp_context=get_context('spawn')) as pool:
            tasks = {name: pool.submit(measure, Path(name)) for name in names}
        # Finish all arms before propagating a failure. An incomplete
        # comparison must never publish a successful combined summary.
        results = {name: task.result() for name, task in tasks.items()}
    else:
        results = {name:measure(Path(name)) for name in names}
    Path('summary.json').write_text(json.dumps(results, indent=2, allow_nan=False)+'\n')
    for name, report in results.items():
        print(name, report['restart'], report['end']['acceleration'])
