"""Illustrate three-radius contrast precision for fixed-source predictions."""
import csv
import json
import numpy as np

r = np.array([120., 152., 184.])
t = np.log(r[1]/r[0])/np.log(r[2]/r[0])
w = np.array([t-1, 1., -t])
np.testing.assert_allclose(w @ np.log(r), 0, atol=1e-14)
rows = list(csv.DictReader(open('bounds.csv', newline='')))
assert len(rows) in (15, 75)
keys = sorted({(row['geometry'], row['grid']) for row in rows})
assert len(keys) == len(rows) // 5
report = {'description': 'Forecast only. Equal standard deviation per radial speed; correlations are illustrative, not measured.',
          'threshold': 'three times linearized contrast standard deviation equals the conservative continuous-halo contrast gap',
          'correlation_model': 'R_ij = rho**abs(i-j)', 'correlations': [0, .5, .9], 'groups': {}}
for geometry, grid in keys:
    group = [row for row in rows if row['geometry'] == geometry and row['grid'] == grid]
    assert len(group) == 5
    out = []
    for rho in report['correlations']:
        cov = rho**np.abs(np.subtract.outer(np.arange(3), np.arange(3)))
        assert np.linalg.eigvalsh(cov).min() > 0
        entries = []
        for row in group:
            velocity = np.array([float(row[f'q_{int(angle)}_kms']) for angle in r])
            assert (velocity > 0).all()
            # log10(g)=2 log10(V)-log10(R)+constant
            gradient = 2*w/(np.log(10)*velocity)
            sigma_per_kms = np.sqrt(gradient @ cov @ gradient)
            lower = float(row['min_gap_lower'])
            upper = float(row['max_gap_upper'])
            # If the enclosed interval crosses zero, no positive separation is certified.
            separation = max(lower, -upper, 0.)
            entries.append({'case': row['case'], 'contrast_gap_lower_dex': lower,
                            'contrast_gap_upper_dex': upper,
                            'max_equal_velocity_sigma_kms': separation/(3*sigma_per_kms)})
        out.append({'rho': rho, 'worst_case': min(entries, key=lambda x: x['max_equal_velocity_sigma_kms']),
                    'cases': entries})
    report['groups'][geometry + '_' + grid] = out
print(json.dumps(report, indent=2, allow_nan=False))
