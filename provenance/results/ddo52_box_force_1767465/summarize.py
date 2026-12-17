#!/usr/bin/env python3
"""Summarize matched 64/128 kpc DDO 52 field and bend changes."""
import csv
import json
from pathlib import Path

root = Path(__file__).resolve().parent
with (root / 'box_gaps.csv').open(newline='') as handle:
    gaps = list(csv.DictReader(handle))
with (root / 'box_rings.csv').open(newline='') as handle:
    rings = list(csv.DictReader(handle))
if len(gaps) != 36 or sum(row['same_sign'] == 'True' for row in gaps) != 36:
    raise ValueError('Expected 36 sign-preserving matched halo scenarios')
summary = dict(n_cases=len(gaps), n_sign_preserved=36, by_case={})
for weighting in ('natural', 'robust'):
    summary['by_case'][weighting] = {}
    for halo in ('nfw', 'dc14'):
        sample = [r for r in gaps if r['weighting'] == weighting and r['halo'] == halo]
        if len(sample) != 9:
            raise ValueError('Incomplete halo parameter grid')
        summary['by_case'][weighting][halo] = {
            'max_abs_delta_gap_dex': max(abs(float(r['signed_change_dex'])) for r in sample),
            'gap_64_range_dex': [min(float(r['gap_64_kpc_dex']) for r in sample),
                                 max(float(r['gap_64_kpc_dex']) for r in sample)],
            'gap_128_range_dex': [min(float(r['gap_128_kpc_dex']) for r in sample),
                                  max(float(r['gap_128_kpc_dex']) for r in sample)],
        }
    sample = [r for r in rings if r['weighting'] == weighting and r['model'] == 'qumond']
    pairs = {}
    for row in sample:
        pairs.setdefault(float(row['angle_arcsec']), {})[int(row['box_kpc'])] = float(row['g_m_s2'])
    if len(pairs) != 12 or any(set(pair) != {64,128} for pair in pairs.values()):
        raise ValueError('Incomplete matched QUMOND force rings')
    summary['by_case'][weighting]['qumond_max_abs_fractional_force_change'] = max(
        abs(pair[128] / pair[64] - 1) for pair in pairs.values())
print(json.dumps(summary, indent=2, allow_nan=False))
