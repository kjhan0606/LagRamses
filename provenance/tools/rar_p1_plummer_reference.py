#!/usr/bin/env python3
"""Compare the Paper I periodic QUMOND stencil with an isolated Plummer sphere.

All variables are dimensionless with G=M=b=1 and a0=0.05. The infinite
Plummer density is sampled at cell centres and is then periodically repeated
with the mean subtracted by the Poisson operator. This benchmark therefore
measures combined finite-box, source-sampling, and force-discretization errors;
it cannot by itself bound errors in a flattened galaxy or in an AMR solve.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from analyze_qumond_spherical_reference import discrete_reference

A0 = 0.05
RADII = (1.0, 2.0, 4.0, 8.0)
CASES = ((128, 32.0), (256, 32.0), (256, 64.0))


def analytic(radius):
    """Inward forces for the isolated spherical Plummer distribution."""
    gnewton = radius / (radius * radius + 1.0) ** 1.5
    nu = 0.5 + np.sqrt(0.25 + A0 / gnewton)
    return gnewton, nu * gnewton


def measure(field, radius, box, nangle=64):
    n = field.shape[1]
    dx = box / n
    angle = (np.arange(nangle) + 0.5) * 2 * np.pi / nangle
    direction = np.stack((np.cos(angle), np.sin(angle), np.zeros(nangle)))
    coords = (box / 2 + radius * direction) / dx - 0.5
    components = np.stack([map_coordinates(field[i], coords, order=1, mode='grid-wrap')
                           for i in range(3)])
    radial = -np.sum(components * direction, axis=0)
    if not np.isfinite(radial).all() or np.any(radial <= 0):
        raise ValueError('nonpositive or nonfinite inward force')
    return float(np.median(radial)), float(np.max(np.abs(radial / np.median(radial) - 1)))


def main(output):
    if output.exists():
        raise FileExistsError(output)
    output.mkdir(parents=True)
    rows = []
    for n, box in CASES:
        dx = box / n
        x = (np.arange(n) + 0.5) * dx - box / 2
        r2 = x[:, None, None] ** 2 + x[None, :, None] ** 2 + x[None, None, :] ** 2
        density = (3.0 / (4.0 * np.pi)) * (1.0 + r2) ** -2.5
        mass = float(density.sum() * dx ** 3)
        del r2
        fields = discrete_reference(density, dx, A0)
        for radius in RADII:
            isolated = analytic(radius)
            for model, field, expected in zip(('newtonian', 'qumond'), fields, isolated, strict=True):
                measured, anisotropy = measure(field, radius, box)
                rows.append(dict(n=n, box=box, dx=dx, radius=radius, model=model,
                    source_mass_in_box=mass, isolated_force=expected, periodic_force=measured,
                    fractional_force_error=measured / expected - 1.0,
                    fractional_speed_error=np.sqrt(measured / expected) - 1.0,
                    max_azimuthal_force_deviation=anisotropy))
        del fields, density
        print(f'completed N={n} L={box:g} dx={dx:g}', flush=True)
    with (output / 'rings.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (output / 'summary.json').write_text(json.dumps(dict(
        source='Plummer sphere with infinite-density profile sampled inside periodic box',
        G=1.0, M=1.0, scale=1.0, a0=A0, radial_rings=list(RADII),
        field_equation='simple-nu QUMOND, no external field',
        comparison='analytic isolated spherical field; grid and finite-box errors are combined',
        cases=[dict(n=n, box=box, dx=box / n) for n, box in CASES],
        limits='not an AMR, isolated-disc, or observed-galaxy accuracy bound',
        rings=rows), indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: rar_p1_plummer_reference.py NEW_OUTPUT_DIRECTORY')
    main(Path(sys.argv[1]))
