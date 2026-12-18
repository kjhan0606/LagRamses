"""Quantify the effect of one hydro flux step on enclosed gas mass."""
from contextlib import redirect_stdout
from pathlib import Path
import json
import runpy
import sys

import numpy as np

# The existing probe checks constant and contact states before returning the
# identical native Fortran fluxes for the actual gas patch.
with Path('flux_summary.json').open('w') as stream, redirect_stdout(stream):
    trial = runpy.run_path('provenance/tools/peak_sonic_flux.py')

u, du = trial['u'], trial['du']
n, level, units = trial['n'], trial['level'], trial['units']
offset = trial['offset']
coords = np.indices((n, n, n), dtype=float) - n // 2 + .5 - offset[:, None, None, None]
r2 = np.sum(coords**2, axis=0)
cell_msun = units.mass_msun / 2**(3 * level)
dx_kpc = units.box_kpc / 2**level
G = 6.67430e-11
msun_kg = 1.98847e30
kpc_m = 3.0856775814913673e19
report = {'mode': sys.argv[1], 'aexp': trial['a'], 'dx_kpc': dx_kpc,
          'note': 'Spherical enclosed gas mass and its Newtonian monopole equivalent. One flux trial, not an evolved galaxy or a QUMOND solution.',
          'steps': []}
for k, step in enumerate(du):
    entry = {'dt_code': trial['dt'] / 2**k, 'radii': []}
    for radius in (4, 8, 12):
        mask = r2 < radius**2
        initial = np.sum(u[0, mask], dtype=np.longdouble) * cell_msun
        drho = step[:, 0, mask].astype(np.longdouble)
        masses = drho.sum(axis=1) * cell_msun
        radius_m = radius * dx_kpc * kpc_m
        factor = G * msun_kg / radius_m**2
        entry['radii'].append({'radius_cells': radius, 'radius_kpc': radius * dx_kpc,
            'initial_mass_msun': float(initial), 'initial_monopole_ms2': float(initial * factor),
            'delta_mass_msun': dict(zip(('llf1','llf9','hllc1','llf0'), map(float,masses))),
            'llf9_minus_llf0_fraction_initial': float((masses[1] - masses[3]) / initial),
            'llf9_minus_llf0_monopole_ms2': float((masses[1] - masses[3]) * factor)})
    report['steps'].append(entry)
print(json.dumps(report, indent=2, allow_nan=False))
