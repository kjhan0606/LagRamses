#!/usr/bin/env python3
"""Re-evaluate published DDO 52 three-ring shapes using archived fields.

The selected velocities were previously accessed and scored. External-field
cases are retrospective sensitivity tests with fixed baryons and geometry,
not an independent sample or a model-selection significance.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RINGS = (36, 72, 108)
KPC_M = 3.0856775814913673e19


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def metrics(v, error, model):
    if np.any(v <= 0) or np.any(error <= 0) or np.any(model <= 0):
        raise ValueError('Expected positive speeds and errors')
    fractions = v / model
    widths = error / model
    threshold = np.max((fractions[:, None] - fractions[None, :]) /
                       (widths[:, None] + widths[None, :]))
    variance_scale = 2 * error / (v * np.log(10))
    log_residual = 2 * np.log10(v / model)
    centred = log_residual - np.average(log_residual, weights=variance_scale**-2)
    return dict(ratio=float(model[-1] / model[0]), T=float(threshold),
                D_shape=float(np.linalg.norm(centred / variance_scale)))


def main():
    score = json.loads((ROOT/'provenance/results/ddo52_score_1662465/score.json').read_text())
    if tuple(score['primary_arcsec']) != RINGS:
        raise ValueError('Unexpected observed radii')
    v = np.asarray(score['circular_speed_km_s'], dtype=float)
    e = np.asarray(score['marginal_error_km_s'], dtype=float)
    fields = read(ROOT/'provenance/results/ddo52_external_field_1767487/external_field_rings.csv')
    baseline = read(ROOT/'provenance/results/ddo52_box_force_1767465/box_rings.csv')
    radii = {}
    for row in baseline:
        if row['weighting']=='natural' and row['box_kpc']=='64' and row['model']=='qumond':
            radii[int(float(row['angle_arcsec']))] = float(row['radius_kpc'])
    radius = np.asarray([radii[ring] for ring in RINGS])
    rows = []
    for weighting in ('natural','robust'):
        for field in ('isolated','axis_0p001','major_0p001','axis_0p01','major_0p01'):
            selected = [row for row in fields if row['weighting']==weighting
                        and row['field_case']==field and row['selection']=='full_ring'
                        and int(float(row['angle_arcsec'])) in RINGS]
            selected.sort(key=lambda r: float(r['angle_arcsec']))
            if tuple(int(float(r['angle_arcsec'])) for r in selected)!=RINGS:
                raise ValueError('Missing or repeated QUMOND rings')
            g = np.asarray([float(row['g_radial_m_s2']) for row in selected])
            speed = np.sqrt(g * radius * KPC_M) / 1000
            rows.append(dict(weighting=weighting, model='qumond', field=field,
                             speeds_km_s=speed.tolist(), **metrics(v,e,speed)))
        selected = [row for row in baseline if row['weighting']==weighting
                    and row['box_kpc']=='64' and row['model']=='nfw_plus_baryons'
                    and int(float(row['angle_arcsec'])) in RINGS]
        selected.sort(key=lambda r: float(r['angle_arcsec']))
        if tuple(int(float(r['angle_arcsec'])) for r in selected)!=RINGS:
            raise ValueError('Missing or repeated NFW rings')
        g = np.asarray([float(row['g_m_s2']) for row in selected])
        speed = np.sqrt(g * radius * KPC_M) / 1000
        rows.append(dict(weighting=weighting, model='nfw', field='no_external',
                         speeds_km_s=speed.tolist(), **metrics(v,e,speed)))
    natural_zero = next(r for r in rows if r['weighting']=='natural'
                        and r['model']=='qumond' and r['field']=='isolated')
    if not (abs(natural_zero['ratio']-1.959)<.002 and abs(natural_zero['T']-1.530)<.003):
        raise ValueError('Zero-field reference does not reproduce manuscript values')
    # The simple interpolation function is applied to a uniform Newtonian input.
    def mond_external(y):
        return 0.5*y + np.sqrt(0.25*y*y+y)
    result = dict(observed_speed_km_s=v.tolist(), observed_error_km_s=e.tolist(),
                  radii_kpc=radius.tolist(),
                  mond_external_over_a0={str(y): float(mond_external(y)) for y in (.001,.01)},
                  scope='retrospective fixed source and geometry; independent linearized speed errors; no environment prior',
                  rows=rows)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__=='__main__':
    if len(sys.argv)!=1:
        raise SystemExit('usage: ddo52_external_shape.py')
    main()
