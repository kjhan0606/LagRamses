"""Measure resolved diagonal expansion without fitting the failing cell."""
import csv
import json
from pathlib import Path
import runpy
import sys

import h5py
import numpy as np

grid = runpy.run_path('grid.py')
bits = grid['CHILD_BITS']
keys = grid['cell_keys']
step = int(sys.argv[1])
assert step in (195, 276)
ref = (json.loads(Path('early.json').read_text())['qumond_endpoint'] if step == 195
       else json.loads(Path('late.json').read_text())['gas'])
target = np.array([1920, 2036, 1914])
rows, peaks, sites = [], [], []
total = 0
volume = 0
minimum = np.inf


def write(name, data):
    with open(f'{name}_{step}.csv', 'x') as out:
        w = csv.DictWriter(out, fieldnames=list(data[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(data)


def measure(h, level):
    global total, volume, minimum
    group = f'level_{level}'
    g, hydro = h['amr'][group], h['hydro'][group]
    n = 2**(level-1)
    xyz = grid['grid_parent_coordinates'](np.column_stack(
        [g[f'xg_{d}'][:] for d in (1, 2, 3)]), level)
    if not len(xyz):
        return
    key = keys(xyz, n)
    order = key.argsort()
    ordered = key[order]
    assert np.all(np.diff(ordered) > 0)
    leaf = g['son_flag'][:].reshape(len(xyz), 8) == 0
    total += int(leaf.sum())
    volume += int(leaf.sum()) * (2**(13-level))**3
    rho, vx, vy, vz, e = [hydro[f'uold_{j}'][:].reshape(leaf.shape) for j in range(1, 6)]
    assert np.isfinite(rho).all() and rho.min() > 0
    e -= .5*(vx**2+vy**2+vz**2)/rho
    assert np.isfinite(e).all() and np.all(e[leaf] > 0)
    minimum = min(minimum, float(e.min(where=leaf, initial=np.inf)))
    valid = leaf.copy()
    score = np.zeros(leaf.shape)
    axes = np.zeros(leaf.shape, dtype=np.int8)
    for d, v in enumerate((vx, vy, vz)):
        v /= rho
        # The sibling is one face neighbour. The other is in an adjacent
        # oct. Mask out absent octs and all coarse-fine transitions.
        for start in range(0, len(key), 65536):
            sl = slice(start, start+65536)
            for side in (0, 1):
                child = np.flatnonzero(bits[:, d] == side)
                sib = child ^ (1 << d)
                sign = 2*side-1
                p = xyz[sl].copy()
                p[:, d] = (p[:, d]+sign) % n
                wanted = keys(p, n)
                index = order[np.minimum(np.searchsorted(ordered, wanted), len(key)-1)]
                ok = (key[index] == wanted)[:, None] & leaf[sl, sib] & leaf[index[:, None], sib]
                valid[sl, child] &= ok
                central = v[sl, child]
                inner = sign*(central-v[sl, sib])
                outer = sign*(v[index[:, None], sib]-central)
                slope = np.maximum(0., np.minimum(inner, outer))
                score[sl, child] += slope**2
                axes[sl, child] += (slope > 0)
    score[~valid] = 0.
    score[valid] *= rho[valid]/(24*e[valid])
    assert np.isfinite(score).all()
    # The test site only checks the calculation after scoring all cells.
    if level == 12:
        loc = np.flatnonzero(key == keys((target//2)[None], n)[0])
        if len(loc):
            i, = loc
            j, = np.flatnonzero((bits == target%2).all(axis=1))
            sites.append(dict(leaf=int(leaf[i,j]), valid=int(valid[i,j]), axes=int(axes[i,j]),
                              score=float(score[i,j]), heat=float(e[i,j]), rho=float(rho[i,j])))
    for k in (1, 3):
        eligible = valid & (axes >= k)
        field = np.where(eligible, score, 0.)
        for cut in (.25, 1., 4., 16.):
            count = int((field > cut).sum())
            rows.append(dict(level=level, leaves=int(leaf.sum()), complete=int(valid.sum()),
                             min_axes=k, eligible=int(eligible.sum()), threshold=cut, flagged=count,
                             direct_extra_leaves=7*count if level < 13 else 0,
                             at_cap=count if level == 13 else 0, peak=float(field.max())))
        if not eligible.any():
            continue
        i, j = np.unravel_index(field.argmax(), field.shape)
        peaks.append(dict(level=level, min_axes=k, score=float(field[i,j]),
                          x=int(2*xyz[i,0]+bits[j,0]), y=int(2*xyz[i,1]+bits[j,1]),
                          z=int(2*xyz[i,2]+bits[j,2]), heat=float(e[i,j]), rho=float(rho[i,j])))
    print(step, level, int(leaf.sum()), int(valid.sum()), float(score.max()), flush=True)


with h5py.File(sys.argv[2]) as h:
    header = h['header'].attrs
    assert int(header['nstep_coarse'].item()) == step
    assert int(header['levelmin'].item()) == 8 and int(header['nlevelmax'].item()) == 13
    np.testing.assert_allclose(header['aexp'].item(), ref['aexp'], rtol=1.e-13, atol=0)
    for level in range(8, 14):
        if f'level_{level}' in h['amr']:
            measure(h, level)
assert volume == 8192**3 and total == ref['leaves']
np.testing.assert_allclose(minimum, ref['min_energy_density_code'], rtol=1.e-9, atol=0)
if step == 276:
    with open('reference.csv') as f:
        check, = [r for r in csv.DictReader(f) if r['gradient'] == 'minmod']
    site, = sites
    assert site['valid'] and site['axes'] == 3
    np.testing.assert_allclose(site['score'], float(check['subcell_over_thermal']), rtol=1.e-10, atol=0)
write('census', rows)
write('peaks', peaks)
Path(f'site_{step}.json').write_text(json.dumps(dict(step=step, leaves=total, site=sites,
    minimum=minimum), allow_nan=False, indent=2)+'\n')
