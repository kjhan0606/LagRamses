#!/usr/bin/env python3
"""Count physical stellar and CDM particles within a cosmological snapshot aperture."""

import argparse
import json
import math
from pathlib import Path

import h5py
import numpy as np


PTYPE_DM, PTYPE_STAR, PTYPE_SINK_CLOUD = (0, 1, 2)
MPC_CM = 3.0856776e24
SOLAR_MASS_G = 1.9891000e33
RHO_CRITICAL_CGS_H2 = 1.8800000e-29
PARTICLE_GOAL = 1_000_000
CHUNK = 262_144


def particle_inventory(snapshot, model, center=None, radius_kpc=None):
    names = ('stars', 'cdm', 'zero_mass_dm_placeholders', 'sink_cloud_records', 'zero_mass_star_records')
    counts, totals = dict.fromkeys(names, 0), dict.fromkeys(names, 0.0)
    stellar_mass_squared = 0.0
    birth_mass, stars_with_birth_mass = 0.0, 0
    with h5py.File(snapshot, 'r') as handle:
        attrs = handle['header'].attrs
        a, box, box_h, h0, om, ob = (
            float(np.asarray(attrs[name]).item())
            for name in ('aexp', 'boxlen', 'boxlen_ini', 'h0', 'omega_m', 'omega_b')
        )
        if (not np.isfinite([a, box, box_h, h0, om, ob]).all() or box != 1.0
                or min(a, box_h, h0, ob) <= 0 or om < ob):
            raise ValueError('expected a cosmological unit-box snapshot with a physical baryon fraction')
        if model == 'qumond' and not math.isclose(om, ob, rel_tol=1e-8):
            raise ValueError('the QUMOND aperture audit expects the baryon-only matter inventory')
        if model == 'lcdm' and om <= ob:
            raise ValueError('the LCDM aperture audit expects a positive CDM density')
        h = h0 / 100
        box_mpc = box_h / h
        physical_box_kpc = a * box_mpc * 1000
        mass_unit = om * RHO_CRITICAL_CGS_H2 * h**2 * (box_mpc * MPC_CM)**3 / SOLAR_MASS_G
        ps = handle['particles']
        size = len(ps['mass'])
        expected_fields = ['ptypep', 'mass']
        if 'mp0' in ps:
            expected_fields.append('mp0')
        if center is not None:
            expected_fields.extend(('x_1', 'x_2', 'x_3'))
            radius_squared = (radius_kpc / physical_box_kpc)**2
        if any(ps[field].shape != (size,) for field in expected_fields):
            raise ValueError('inconsistent HDF5 particle arrays')

        for start in range(0, size, CHUNK):
            block = slice(start, start + CHUNK)
            mass, ptype = ps['mass'][block], ps['ptypep'][block]
            if not np.isfinite(mass).all() or np.any(mass < 0) or ptype.dtype.kind not in 'iu':
                raise ValueError('invalid particle mass or type')
            if np.any(~np.isin(ptype, (PTYPE_DM, PTYPE_STAR, PTYPE_SINK_CLOUD))):
                raise ValueError('snapshot contains particle families outside the CDM and baryon-only models')
            dm = ptype == PTYPE_DM
            positive = mass > 0
            if model == 'qumond' and np.any(dm & positive):
                raise ValueError('positive-mass CDM in a baryon-only QUMOND output')
            if center is None:
                inside = np.ones(len(mass), dtype=bool)
            else:
                delta = np.column_stack([ps[f'x_{axis}'][block] for axis in (1, 2, 3)]) - center
                if not np.isfinite(delta).all():
                    raise ValueError('nonfinite particle positions')
                delta -= np.rint(delta)
                inside = np.sum(delta**2, axis=1) <= radius_squared
            star = ptype == PTYPE_STAR
            groups = (star & positive, dm & positive, dm & ~positive, ptype == PTYPE_SINK_CLOUD, star & ~positive)
            for name, family in zip(names, groups):
                selected = mass[inside & family].astype(float)
                counts[name] += len(selected)
                totals[name] += float(selected.sum())
                if name == 'stars':
                    stellar_mass_squared += float(np.sum(selected**2))

            if 'mp0' in ps:
                birth = ps['mp0'][block][inside & star & positive]
                available = np.isfinite(birth) & (birth > 0)
                stars_with_birth_mass += int(np.count_nonzero(available))
                birth_mass += float(birth[available].sum(dtype=float))

    result = {
        name: {
            'count': counts[name],
            'total_mass_msun': mass_unit * totals[name],
            'mean_mass_msun': mass_unit * totals[name] / counts[name] if counts[name] else None,
        }
        for name in names
    }
    result['stars']['effective_number_by_mass'] = (
        totals['stars']**2 / stellar_mass_squared if stellar_mass_squared else None
    )
    result['stars']['count_with_recorded_birth_mass'] = stars_with_birth_mass
    result['stars']['mean_recorded_birth_mass_msun'] = (
        mass_unit * birth_mass / stars_with_birth_mass if stars_with_birth_mass else None
    )
    physical_count = counts['stars'] + counts['cdm']
    # This inventory has no verified origin/refinement classification. A raw
    # aperture count below the target rules out a subset reaching it, but a
    # count at or above the target cannot certify high-resolution membership.
    # Whole-box counts never establish the number belonging to one galaxy.
    numeric_threshold = None if center is None else physical_count >= PARTICLE_GOAL
    high_resolution_target = False if numeric_threshold is False else None
    return {
        'snapshot': str(snapshot),
        'model': model,
        'aexp': a,
        'physical_box_kpc': physical_box_kpc,
        'one_code_mass_unit_msun': mass_unit,
        'selection': 'whole_box' if center is None else 'physical_periodic_sphere',
        'center_in_unit_box': center,
        'radius_physical_kpc': radius_kpc,
        'particle_families': result,
        'physical_stars_plus_cdm_count': physical_count,
        'aperture_particle_target': PARTICLE_GOAL,
        'aperture_raw_count_at_least_target': numeric_threshold,
        'aperture_meets_particle_target': high_resolution_target,
        'particle_resolution_qualification': (
            'Not evaluated: stellar and CDM origin/refinement classes require an independent audit.'
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('snapshot', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--model', required=True, choices=('lcdm', 'qumond'))
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument('--whole-box', action='store_true')
    selection.add_argument('--center', nargs=3, type=float, metavar=('X', 'Y', 'Z'), help='center in unit-box coordinates')
    parser.add_argument('--radius-kpc', type=float, help='physical sphere radius for --center')
    args = parser.parse_args()
    if args.center is not None:
        if not all(0 <= coord < 1 for coord in args.center):
            parser.error('--center coordinates must lie in [0, 1)')
        if args.radius_kpc is None or not math.isfinite(args.radius_kpc) or args.radius_kpc <= 0:
            parser.error('--center requires a finite positive --radius-kpc')
    elif args.radius_kpc is not None:
        parser.error('--radius-kpc requires --center')
    report = particle_inventory(args.snapshot, args.model, args.center, args.radius_kpc)
    with args.output.open('x', encoding='utf-8') as stream:
        stream.write(json.dumps(report, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
