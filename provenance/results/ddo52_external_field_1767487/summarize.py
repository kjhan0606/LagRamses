#!/usr/bin/env python3
"""Summarize paired external-field changes against each zero-field result."""
import csv
import json
from pathlib import Path

root = Path(__file__).resolve().parent
with (root / 'external_field_gaps.csv').open(newline='') as handle:
    rows = list(csv.DictReader(handle))
if len(rows) != 30:
    raise ValueError('Expected two maps, five fields and three selections')
index = {(r['weighting'], r['field_case'], r['selection']): r for r in rows}
if len(index) != 30:
    raise ValueError('Duplicate condition')
results = []
for w in ('natural','robust'):
    for selection in ('full_ring','positive_major_axis','negative_major_axis'):
        baseline = index[w, 'isolated', selection]
        for field in ('axis_0p001','major_0p001','axis_0p01','major_0p01'):
            row = index[w, field, selection]
            q = float(row['qumond_contrast_dex'])
            q0 = float(baseline['qumond_contrast_dex'])
            n = float(row['nfw_contrast_dex'])
            n0 = float(baseline['nfw_contrast_dex'])
            if abs(n - n0) > 1e-14:
                raise ValueError('NFW control changed between field cases')
            results.append(dict(weighting=w, selection=selection, field=field,
                g_newtonian_external_over_a0=float(row['g_next_over_a0']),
                qumond_zero_dex=q0, qumond_field_dex=q, delta_qumond_dex=q-q0,
                nfw_fixed_dex=n, gap_zero_dex=q0-n, gap_field_dex=q-n))
full = [r for r in results if r['selection']=='full_ring']
sectors = [r for r in results if r['selection']!='full_ring']
summary = dict(n_cases=len(results),
    full_ring_max_abs_delta_dex=max(abs(r['delta_qumond_dex']) for r in full),
    sector_max_abs_delta_dex=max(abs(r['delta_qumond_dex']) for r in sectors),
    full_ring_all_gaps_negative=all(r['gap_field_dex'] < 0 for r in full),
    cases=results)
print(json.dumps(summary, indent=2, allow_nan=False))
