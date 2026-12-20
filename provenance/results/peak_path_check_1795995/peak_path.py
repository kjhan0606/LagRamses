"""Reconstruct gas trajectories between two stored epochs in each registered zoom."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import map_coordinates
import peak_gas_impulse as gas


def lattice(n):
    return np.indices((n,)*3, dtype=float) - (n-1)*.5


def sample(grid, x):
    # Never supply a boundary condition outside the measured region.
    y = map_coordinates(grid, x+(len(grid)-1)*.5, order=1, cval=np.nan, prefilter=False)
    assert np.isfinite(y).all()
    return y


def transport(start, coefficients, steps):
    # In supercomoving variables dx_box/dtau = v_code. Coefficients
    # are in cells per unit fraction of the full time interval.
    def velocity(t, x):
        field = coefficients[-1]
        for c in coefficients[-2::-1]:
            field = field*t+c
        return np.stack([sample(component, x) for component in field])
    x = start.copy()
    h = 1./steps
    for i in range(steps):
        t = i*h
        a = velocity(t, x)
        b = velocity(t+h/2, x+a*(h/2))
        c = velocity(t+h/2, x+b*(h/2))
        d = velocity(t+h, x+c*h)
        x += (h/6)*(a+2*b+2*c+d)
    return x


def deformation(end, order):
    return np.stack([np.stack([gas.grad(x, d, order, 1.) for d in range(3)], axis=-1)
                     for x in end], axis=-2)


def coefficients(v0, v1, acc0, acc1, dt, method):
    v = v0*dt/gas.DX
    diff = (v1-v0)*dt/gas.DX
    if method == 'linear':
        return v, diff
    left, right = [a*(dt**2/gas.DX) for a in (acc0, acc1)]
    return v, left, 3*diff-2*left-right, left+right-2*diff


def test():
    # Time-dependent anisotropic expansion, compression and translation.
    rates = np.array([.022, -.025, -.006])[:, None, None, None]
    grid, z = lattice(18), lattice(10)
    delta = np.array([.8, -.32, .54])[:, None, None, None]
    v = (grid+delta)*rates
    for method in ('linear', 'hermite'):
        c = coefficients(v, v*1.5, v*.5/gas.DX, v*.5/gas.DX, gas.DX, method)
        y = transport(z, c, 8)
        np.testing.assert_allclose(y, (z+delta)*np.exp(1.25*rates)-delta, atol=2.e-11, rtol=0)
        for order in (2, 4):
            np.testing.assert_allclose(np.linalg.det(deformation(y, order)),
                                       np.exp(1.25*rates.sum()), atol=2.e-11, rtol=0)
    try:
        sample(v[0], z+20.)
    except AssertionError:
        return
    raise AssertionError('accepted extrapolation')


def endpoint(name, centre, index, reference):
    (rho, v, g, p), meta = gas.read(name, centre, index, primitives=True)
    assert meta == reference
    adv, pressure = gas.hydro(rho, v, p, 4, gas.DX)
    return gas.core(rho), gas.core(v), gas.core(g)+adv+pressure, meta


def run(site):
    test()
    meta = json.loads(Path('site.json').read_text())
    prior = json.loads(Path('prior.json').read_text())
    assert site == meta['site'] == prior['site']
    centre = ((np.asarray(meta['original_xyz'])+meta['shift_xyz'])%256)*64+32
    np.testing.assert_array_equal(centre, prior['centre'])
    x = lattice(68)
    x0 = gas.core(x)
    r2 = np.sum(x0*x0, axis=0)
    masks = {r:r2<r*r for r in (8, 16, 32)}
    report = dict(site=site, centre=centre.tolist(), synthetic='affine RK4 and boundary tests passed',
                  method='two stored Eulerian velocity fields, no particle IDs', branches={})
    rows = []
    for m in 'qnl':
        ref = prior['inputs'][m]
        rho0, v0, d0, first = endpoint(m+'0', centre, 0, ref[0])
        rho1, v1, d1, last = endpoint(m+'1', centre, 1, ref[1])
        dt = last['time']-first['time']
        assert dt > 0
        ratio = last['a']/first['a']
        np.testing.assert_allclose(ratio, last['dx_kpc']/first['dx_kpc'], rtol=1.e-12)
        report['branches'][m] = dict(first=first, last=last, background_volume_factor=ratio**3)
        mass = sample(rho0, x0)
        eulerian = sample(rho1, x0)
        previous = {}
        for kind, steps in [('linear', 4), ('hermite', 2), ('hermite', 4)]:
            coeff = coefficients(v0, v1, d0, d1, dt, kind)
            pos = transport(x, coeff, steps)
            moved = gas.core(pos)
            jac = deformation(pos, 4)
            det = np.linalg.det(jac)
            det2 = np.linalg.det(deformation(pos, 2))
            assert np.min(det) > 0 and np.min(det2) > 0
            final = sample(rho1, moved)
            local_error = final*det/mass-1.
            shortest = np.linalg.svd(jac, compute_uv=False)[..., -1]
            for r, mask in masks.items():
                w = mass[mask]/mass[mask].sum()
                assert mask.sum() == prior['fields'][m][str(r)]['centred']['cells']
                vol = det[mask].mean()
                bulk = (moved-x0)[:, mask] @ w
                key = (kind, steps, r)
                previous[key] = vol
                rows.append(dict(branch=m, radius=r, method=kind, steps=steps, samples=int(mask.sum()),
                    bulk_cells=np.linalg.norm(bulk), comoving_change=vol-1,
                    physical_change=vol*ratio**3-1, comoving_shrinking=(det[mask]<1).mean(),
                    physical_shrinking=(det[mask]*ratio**3<1).mean(),
                    min_physical_stretch=shortest[mask].min()*ratio,
                    along_path_density_change=w@(final[mask]/mass[mask]-1),
                    fixed_density_change=eulerian[mask].sum()/mass[mask].sum()-1,
                    mass_error=w@local_error[mask], rms_mass_error=np.sqrt(w@(local_error[mask]**2)),
                    gradient_shift=det2[mask].mean()-vol,
                    step_shift=vol-previous[kind, 2, r] if kind == 'hermite' and steps == 4 else '',
                    interpolation_shift=vol-previous['linear',4,r] if kind == 'hermite' and steps == 4 else ''))
    with open('volume.csv','x') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            assert all(np.isfinite(v) for v in row.values() if not isinstance(v, str))
            writer.writerow(row)
    Path('summary.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    run(sys.argv[1])
