"""Compare the branch speed excess at identical DDO 154 radii in periodic boxes."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


def read_run(directory):
    summary = json.loads((directory / 'summary.json').read_text())
    fractions = [0., .25, 1.]
    if [s['fraction'] for s in summary['results']] != fractions:
        raise ValueError(f'Missing solver summary in {directory}')
    for result in summary['results']:
        if (result['status'] != 0 or not 0 <= result['residual'] <= 1e-9
                or not 0 <= result['sum_potential_relative_l2'] <= 1e-11):
            raise ValueError(f'Failed field solve in {directory}')
    with (directory / 'curves.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 39:
        raise ValueError(f'Incomplete curves in {directory}')
    radii = np.arange(120., 301., 15.) * 4040 * np.pi / 648000
    signals = []
    for fraction in fractions:
        data = sorted((row for row in rows if float(row['fraction']) == fraction),
                      key=lambda row: float(row['radius_kpc']))
        np.testing.assert_allclose([float(row['radius_kpc']) for row in data], radii, rtol=1e-13)
        vbar, opposite, positive = np.array([[float(row[key]) for row in data]
                                             for key in ('bar_kms', 'opposite_eh_kms', 'positive_eh_kms')])
        for speed in (vbar, opposite, positive):
            if not np.all(np.isfinite(speed) & (speed > 0)):
                raise ValueError('Invalid circular speed')
        if fraction == 1:
            for speed in (opposite, positive):
                np.testing.assert_allclose(speed, vbar, rtol=1e-11, atol=0)
        signals.append(100 * (positive / opposite - 1))
    mass = [summary['stellar_mass_msun'], summary['gas_mass_msun']]
    return (summary['box_kpc'], summary['mesh']), np.array(signals), mass


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('runs', type=Path, nargs='+')
    args = parser.parse_args()
    fields, masses = {}, {}
    for directory in args.runs:
        key, signal, mass = read_run(directory)
        if key in fields:
            raise ValueError(f'Duplicate box and mesh {key}')
        fields[key], masses[key] = signal, mass
    a, b, c, d, e = (20, 64), (20, 128), (40, 128), (40, 256), (80, 256)
    if set(fields) not in ({a, b, c}, {a, b, c, d, e}):
        raise ValueError('Unexpected set of box sizes and resolutions')
    pairs = [(a, b), (a, c)]
    if d in fields:
        pairs += [(c, d), (b, d), (c, e)]
    report = []
    for first, second in pairs:
        if first[0]/first[1] == second[0]/second[1]:
            np.testing.assert_allclose(masses[first], masses[second], rtol=1e-11)
        for f, old, new in zip([0., .25, 1.], fields[first], fields[second], strict=True):
            change = abs(new-old)
            report.append(dict(first=first, second=second, twin_fraction=f,
                               min_excess_percent=float(min(new)), max_excess_percent=float(max(new)),
                               max_change_pp=float(max(change)),
                               rings_with_excess_above_change=(int(sum(np.minimum(old,new) > change))
                                                               if f < 1 else None)))
    interaction = None
    if d in fields:
        interaction = np.max(abs((fields[d]-fields[c])-(fields[b]-fields[a])), axis=1).tolist()
    with Path('comparison.json').open('x') as out:
        json.dump(dict(comparisons=report, interaction_max_pp_by_fraction=interaction),
                  out, indent=2, allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
