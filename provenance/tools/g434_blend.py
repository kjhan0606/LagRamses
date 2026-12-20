"""Offline one-pass conservative blending test with an independent expansion control."""
import csv
from itertools import product
from pathlib import Path
import runpy
import subprocess

import numpy as np

x = runpy.run_path('test.py')
assert Path('exchange.csv').read_bytes() == Path('prior_exchange.csv').read_bytes()
K, heat, gamma = x['K'], x['energy'], x['gamma']
steps = (.085, .0425)


def write(name, rows):
    with open(name+'.csv', 'x') as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        out.writeheader()
        for row in rows:
            assert all(np.isfinite(y) for y in row.values() if not isinstance(y, str))
            out.writerow(row)


def mix(old, near, floor, high, low, center, trigger):
    # Estimate a common mixing fraction on each cell's six faces, then
    # reconcile shared faces once. Report any failures after reconciliation.
    a = old + high.sum(axis=1)
    b = old + low.sum(axis=1)
    selected = K(a) < trigger * floor
    alpha = np.zeros(len(old))
    alpha[selected] = 1.
    active = np.flatnonzero(selected & (K(b) >= floor))
    if len(active):
        lo, hi = np.zeros(len(active)), np.ones(len(active))
        for _ in range(48):
            mid = (lo+hi)*.5
            state = a[active] + mid[:, None]*(b[active]-a[active])
            ok = K(state) >= floor[active]
            lo = np.where(ok, lo, mid)
            hi = np.where(ok, mid, hi)
        alpha[active] = hi
    i, s = np.nonzero(near >= 0)
    w = np.zeros(near.shape)
    w[i, s] = np.maximum(alpha[i], alpha[near[i, s]])
    flux = high + w[..., None]*(low-high)
    np.testing.assert_array_equal(flux[i, s], -flux[near[i, s], s^1])
    exterior = flux[near < 0]
    np.testing.assert_array_equal(exterior, high[near < 0])
    new = old + flux.sum(axis=1)
    net = (new.astype(np.longdouble)-old).sum(axis=0)
    expected = exterior.sum(axis=0, dtype=np.longdouble)
    norm = (abs(old)+abs(new)+abs(flux).sum(axis=1)).sum(axis=0, dtype=np.longdouble)
    err = float((abs(net-expected)/np.maximum(norm, 1.e-100)).max())
    assert err < 1.e-14
    failed = K(new) < trigger * floor
    info = dict(trigger=trigger, flagged=int(selected.sum()), faces=int((w>0).sum()//2),
                unresolved=int(failed.sum()), interior_unresolved=int((failed & (near>=0).all(axis=1)).sum()),
                weight_min=w[center].min(), weight_max=w[center].max(),
                K_ratio=K(new)[center]/floor[center], heat_ratio=heat(new)[center]/heat(old)[center],
                worst=float(np.min(K(new)/floor)), balance=err)
    return new, info


rows = []
for t, dt in enumerate(steps):
    for threshold in (.9, .95, .99):
        state, info = mix(x['old'], x['neighbors'], x['kmin'], *x['flux'][t], x['target'], threshold)
        assert info['flagged'] == 1 and info['faces'] == 6
        rows.append(dict(dt=dt, **info))
write('local', rows)

# An independent 4^3 patch. Its centre and the six adjacent cells
# have complete stencils, including across all internal oct boundaries.
site = x['old'][x['target']]
den, e0 = site[0], heat(site)
with open('gradients.csv') as f:
    ref = next(csv.DictReader(f))
assert ref['gradient'] == 'centred'
dv = np.array([float(ref[c]) for c in 'xyz'])
origins = np.array(list(product((-2, 0), repeat=3)))
bits = np.array([[i&1, (i>>1)&1, (i>>2)&1] for i in range(8)])
xyz = (origins[:, None]+bits).reshape(-1, 3)
lookup = {tuple(p): i for i, p in enumerate(xyz)}
center = lookup[(0, 0, 0)]
near = np.array([[lookup.get(tuple(p+off), -1) for off in x['offsets']] for p in xyz])
grid = np.moveaxis(np.indices((6, 6, 6)), 0, -1)-2
cases = [(frame, bulk, factor, dv/factor if factor else np.zeros(3))
         for frame, bulk in [('static', np.zeros(3)), ('bulk', site[1:4]/den)]
         for factor in (0, 1, 2, 4, 8, 16, 32, 64, 128)]


def initial(pos, v, grad):
    d = np.zeros((*pos.shape[:-1], 21))
    vel = v + pos*grad
    d[..., 0] = den
    d[..., 1:4] = den*vel
    d[..., 4] = e0 + den*(.5*np.sum(vel**2, axis=-1)+(grad@grad)/24)
    d[..., 6:8] = den*np.array([.76, .24])
    return d


Path('smooth').mkdir()
with open('smooth/stencils.bin', 'xb') as out:
    np.array([len(cases)*8], dtype=np.int32).tofile(out)
    for _, v, _, grad in cases:
        for origin in origins:
            initial(grid+origin, v, grad).ravel(order='F').tofile(out)
subprocess.run(['../driver'], cwd='smooth', check=True)
raw = np.fromfile('smooth/exchanges.bin').reshape(len(cases), 8, 2, 2, 8, 6, 18)
flux = raw.transpose(0, 2, 3, 1, 4, 5, 6).reshape(len(cases), 2, 2, 64, 6, 18)
with open('expansion.csv') as f:
    refs = {(r['frame'], int(r['refinement']), float(r['dt_over_dx']), r['method']):
            float(r['thermal_error']) for r in csv.DictReader(f)}
rows = []
for j, (frame, v, factor, grad) in enumerate(cases):
    old = initial(xyz, v, grad)[:, :18]
    floor = np.full(len(old), (e0+den*(grad@grad)/24)/den**gamma)
    for t, dt in enumerate(steps):
        stretch = 1.+dt*4096*grad
        thermal = e0/stretch.prod()**gamma
        variance = den/stretch.prod()*np.sum((grad/stretch)**2)/24
        errors = []
        for face, name in zip(flux[j, t], ('HLLC2', 'LLF9')):
            value = (heat(old+face.sum(axis=1))[center]-variance-thermal)/thermal
            np.testing.assert_allclose(value, refs[frame, factor, dt*4096, name], rtol=0, atol=1.e-10)
            errors.append(value)
        for threshold in (.9, .95, .99, .999):
            state, info = mix(old, near, floor, *flux[j, t], center, threshold)
            error = (heat(state)[center]-variance-thermal)/thermal
            rows.append(dict(frame=frame, refinement=factor, dt=dt, high=errors[0],
                             low=errors[1], mixed=error, **info))
write('smooth', rows)
