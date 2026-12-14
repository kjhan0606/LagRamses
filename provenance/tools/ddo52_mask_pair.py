"""Compare two SMOOTH thresholds on one injected DDO 52 cube."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy.io import fits

from ddo52_hi_refit import (CUBE_FILENAME, PARAM_FILENAME, PRIMARY, RADII,
                            contrast_weights, speed_contrast)


def alternative(base, other):
    lines = (base / PARAM_FILENAME).read_text().splitlines()
    for key in ('MASK SMOOTH', 'BLANKCUT 2.5', 'TWOSTAGE false', 'FACTOR 2',
                f'FITSFILE {base.resolve()/CUBE_FILENAME}', f'OUTFOLDER {base.resolve()/"fit"}'):
        if lines.count(key) != 1:
            raise ValueError(f'Unexpected parameter file, missing or repeated {key}')
    other.mkdir()
    for name in (CUBE_FILENAME, 'cube_input.json'):
        (other / name).symlink_to((base / name).resolve())
    lines[lines.index('BLANKCUT 2.5')] = 'BLANKCUT 2.0'
    lines[lines.index(f'OUTFOLDER {base.resolve()/"fit"}')] = f'OUTFOLDER {other.resolve()/"fit"}'
    (other / PARAM_FILENAME).write_text('\n'.join(lines)+'\n')


def score(rows, truth):
    np.testing.assert_array_equal([float(r['radius_arcsec']) for r in rows], RADII)
    good = np.array([r['usable_refit'] == 'True' for r in rows])
    primary = np.isin(RADII, PRIMARY)
    _, (weights,) = contrast_weights(np.log10(PRIMARY), 1)
    result = dict(missing_arcsec=RADII[~good].tolist(), complete=bool(good.all()))
    for name, key in [('rotation', 'vrot'), ('dispersion', 'dispersion')]:
        injected = np.asarray(truth[name+'_kms'])
        np.testing.assert_array_equal(injected, [float(r[key+'_published_km_s']) for r in rows])
        recovered = np.array([float(r[key+'_refit_km_s']) if use else np.nan
                              for r, use in zip(rows, good)])
        if not np.all(np.isfinite(recovered[good]) & (recovered[good] > 0)):
            raise ValueError('Invalid recovered speed')
        result[name+'_errors_kms'] = [float(x) if ok else None
                                     for x, ok in zip(recovered-injected, good)]
        if name == 'rotation':
            result['injected_dex'] = speed_contrast(injected[primary], weights)
            result['recovered_dex'] = (speed_contrast(recovered[primary], weights)
                                       if good[primary].all() else None)
    result['error_dex'] = (None if result['recovered_dex'] is None else
                           result['recovered_dex']-result['injected_dex'])
    return result


def compare(base, other):
    for filename in (CUBE_FILENAME, 'cube_input.json'):
        if not (base / filename).samefile(other / filename):
            raise ValueError('Both fits must use the identical injected data')
    truth = json.loads((base/'cube_input.json').read_text())['calibration']
    report = dict(seed=truth['seed'], radii_arcsec=RADII.tolist())
    for label, path in [('standard', base), ('relaxed', other)]:
        with (path/'comparison.csv').open() as handle:
            report[label] = score(list(csv.DictReader(handle)), truth)
    with fits.open(base/'fit/mask.fits') as a, fits.open(other/'fit/mask.fits') as b:
        x, y = a[0].data, b[0].data
        if x.shape != y.shape or np.any(x > y) or not np.any(x < y):
            raise ValueError('Relaxed mask must strictly expand the standard mask')
        report['added_voxels'] = int(np.count_nonzero(x < y))
    first, second = report['standard'], report['relaxed']
    complete = first['complete'] and second['complete']
    report['paired_delta_dex'] = second['recovered_dex']-first['recovered_dex'] if complete else None
    report['opposite_signs'] = first['recovered_dex']*second['recovered_dex'] < 0 if complete else None
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['prepare', 'compare'])
    parser.add_argument('base', type=Path)
    parser.add_argument('other', type=Path)
    args = parser.parse_args()
    if args.action == 'prepare':
        alternative(args.base, args.other)
    else:
        print(json.dumps(compare(args.base, args.other), indent=2, allow_nan=False))
