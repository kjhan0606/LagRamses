"""Compare matching AMR leaves from the early 63 and 127 QUMOND runs."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import cell_keys, grid_parent_coordinates


def attr(h, key):
    return np.asarray(h['header'].attrs[key]).item()


def compare(old_path, new_path):
    fields = [('hydro', f'uold_{i}') for i in range(1, 20)]
    fields += [('gravity', name) for name in ('phi', 'f_1', 'f_2', 'f_3')]
    totals = {f'{cat}/{name}': dict(max_diff=0., max_scale=0., diff2=0., ref2=0., count=0)
              for cat, name in fields}
    level_counts = {}
    with h5py.File(old_path, 'r') as old, h5py.File(new_path, 'r') as new:
        for f, mode in ((old, 63), (new, 127)):
            assert attr(f, 'qumond_source_mode') == mode
            assert attr(f, 'qumond_source_generation') == attr(f, 'nstep_coarse') == 8
            assert attr(f, 'qumond_birth_level') == 14
            assert len(f['particles/mass']) == 0 and np.asarray(f['sinks'].attrs['nsink']).item() == 0
        for key in ('aexp', 'time', 'qumond_proper_time', 'boxlen_ini', 'h0', 'omega_m', 'omega_b'):
            np.testing.assert_allclose(attr(old, key), attr(new, key), rtol=1e-12, atol=0)
        epoch = float(attr(old, 'aexp'))
        for level in range(8, 15):
            name = f'level_{level}'
            grids = [f[f'amr/{name}'] for f in (old, new)]
            keys = []
            orders = []
            for grid in grids:
                centres = np.column_stack([grid[f'xg_{axis}'][:] for axis in (1, 2, 3)])
                key = cell_keys(grid_parent_coordinates(centres, level), 2**(level - 1))
                order = np.argsort(key)
                if np.any(np.diff(key[order]) == 0):
                    raise ValueError(f'duplicate grid key at level {level}')
                keys.append(key[order]); orders.append(order)
            np.testing.assert_array_equal(keys[0], keys[1])
            flags = [g['son_flag'][:].reshape(-1, 8)[o] for g, o in zip(grids, orders)]
            np.testing.assert_array_equal(flags[0], flags[1])
            if not np.isin(flags[0], (0, 1)).all():
                raise ValueError(f'invalid child flag at level {level}')
            leaf = flags[0] == 0
            level_counts[str(level)] = int(leaf.sum())
            for category, field in fields:
                arrays = [f[f'{category}/{name}/{field}'][:].reshape(-1, 8)[o]
                          for f, o in zip((old, new), orders)]
                a, b = (x[leaf] for x in arrays)
                if not np.isfinite(a).all() or not np.isfinite(b).all():
                    raise ValueError(f'nonfinite {name}/{category}/{field}')
                item = totals[f'{category}/{field}']
                if len(a):
                    delta = b - a
                    item['max_diff'] = max(item['max_diff'], float(np.max(np.abs(delta))))
                    item['max_scale'] = max(item['max_scale'], float(np.max(np.abs(a))), float(np.max(np.abs(b))))
                    item['diff2'] += float(np.dot(delta, delta))
                    item['ref2'] += float(np.dot(a, a))
                    item['count'] += len(a)
    result = {}
    for field, row in totals.items():
        if row['count'] != sum(level_counts.values()):
            raise ValueError(f'incomplete leaf coverage for {field}')
        result[field] = {'max_absolute_difference': row['max_diff'],
                         'max_difference_over_peak': row['max_diff']/row['max_scale'] if row['max_scale'] else 0.,
                         'rms_difference_over_reference_rms': float(np.sqrt(row['diff2']/row['ref2'])) if row['ref2'] else None}
        if not row['max_scale'] and row['max_diff']:
            raise ValueError(f'invalid zero scale for {field}')
    return {'aexp': epoch, 'mode_old': 63, 'mode_new': 127,
            'leaves_by_level': level_counts, 'total_leaves': sum(level_counts.values()),
            'fields': result,
            'scope': ('No-birth early checkpoint; mode and executable both differ. '
                      'Potential has gauge freedom. Not a galaxy or a feedback validation.')}


if __name__ == '__main__':
    assert len(sys.argv) == 3
    print(json.dumps(compare(Path(sys.argv[1]), Path(sys.argv[2])), indent=2, allow_nan=False))
