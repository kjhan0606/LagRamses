"""Compare the two archived z39 catalogues. No arrays from the zoom are read."""
from pathlib import Path
import json
import math
import subprocess

here = Path(__file__).resolve().parent
reference = here.parents[1] / 'g451_overdensity_1924011/measured'


def check_counts(row, census):
    for k in ('radius_kpc', 'fine_cdm_count', 'coarse_cdm_count'):
        assert row[k] == census[k], k
    x, y = (s['coarse_cdm_fraction'] for s in (row, census))
    assert x is y is None or math.isclose(x, y, rel_tol=1.e-9, abs_tol=1.e-12)


def verify():
    if not __debug__:
        raise SystemExit('Use Python without -O')
    for folder in (here, reference):
        subprocess.run(['sha256sum', '--strict', '--quiet', '-c', 'artifacts.sha256'], cwd=folder, check=True)
    assert (here / 'snapshots.txt').read_bytes() == (reference / 'snapshots.txt').read_bytes()
    assert (here / 'COMPLETE').read_text().strip() == 'G451_APERTURES39_MEASURED'
    previous = json.loads((reference / 'resolution.json').read_text())
    comparison = json.loads((here / 'comparison.json').read_text())
    assert previous['stage'] == 'z39' and set(comparison) == {'l', 'q'}
    models = previous['models']
    assert models['q']['inventory']['cdm'] == 0
    for m in models.values():
        assert m['inventory']['stars'] == m['inventory']['sinks'] == 0
    for site, record in comparison.items():
        assert record['peak_model'] == site and record['cdm_model'] == 'l'
        assert record['step'] == models['l']['step'] == 1020
        assert record['current_centre'] == previous['peak_centres_box'][site]
        rows = record['current_proper']
        assert [r['radius_kpc'] for r in rows] == [.25, .5, 1., 2., 4., 8., 12., 16., 20.87]
        for row, sphere in zip(rows[:6], models['l']['peak_apertures'][site], strict=True):
            check_counts(row, sphere)
        assert [r['coarse_cdm_count'] for r in rows[5:]] == (
            [0, 0, 0, 0] if site == 'l' else [0, 4801, 22470, 54889])
        for left, right in zip(*(models[m]['peak_apertures'][site] for m in 'lq'), strict=True):
            assert left['radius_kpc'] == right['radius_kpc']
            if left['radius_kpc'] in (2., 4., 8.):
                if site == 'l':
                    assert left['gas_lower_msun'] > right['gas_upper_msun']
                else:
                    for x, y in ((left, right), (right, left)):
                        assert x['gas_lower_msun'] <= y['gas_msun'] <= x['gas_upper_msun']
    return previous, comparison


if __name__ == '__main__':
    verify()
    print('Verified the z39 centres, 12 common CDM counts and gas aperture bounds.')
