"""Gas peculiar velocities in comoving shells about two fixed zoom centres."""
import json
from pathlib import Path

import numpy as np

from peak_density_growth import snapshot
from peak_mass_weights import weights
from peak_paired_shells import dx, radii, sites, target, vertex
from peak_seed_force_audit import read


def geometry(r, order):
    n = 2*r
    inner, e = weights(r, n, order)
    ball, f = weights(n, n, order)
    assert max(abs(e), abs(f)) < .001
    shell = ball - inner*((1+e)/(8*(1+f)))
    assert shell.min() > -1e-12
    shell = np.maximum(shell, 0)
    shell /= shell.sum()
    pos = np.indices(ball.shape, dtype=float) - n + .5
    radius = np.sqrt(np.sum(pos*pos, axis=0))
    return inner, ball, shell, pos / radius, radius


def profile(delta, velocity, geom):
    inner, ball, shell, direction, radius = geom
    i, n = len(delta)//2, len(ball)//2
    cut = (slice(i-n, i+n),)*3
    d = delta[cut]
    v = velocity[(slice(None), *cut)]
    mass = (1+d)*ball
    w = (1+d)*shell
    w /= w.sum()
    # Subtract the translation of gas inside 2R. Positive means inward.
    bulk = np.array([(u*mass).sum()/mass.sum() for u in v])
    radial = sum((b-u)*axis for b, u, axis in zip(bulk, v, direction))
    mean = (radial*w).sum()
    return dict(excess=((inner-shell)*d).sum(), inward_kms=mean,
                scatter_kms=np.sqrt(((radial-mean)**2*w).sum()),
                inward_mass_fraction=w[radial > 0].sum(),
                mean_radius_cells=(radius*w).sum(), bulk_kms=bulk.tolist())


def control():
    g = geometry(4, 16)
    d = np.zeros_like(g[0])
    v = np.broadcast_to(np.array([2., -1., 3.])[:, None, None, None], (3, *d.shape))
    p = profile(d, v, g)
    np.testing.assert_allclose([p['inward_kms'], p['scatter_kms']], 0, atol=1e-13)
    p = profile(d, v - .125*g[3]*g[4], g)
    np.testing.assert_allclose(p['inward_kms'], .125*p['mean_radius_cells'], rtol=1e-13)
    np.testing.assert_allclose(p['inward_mass_fraction'], 1, atol=1e-13)


def process(site, models, reference):
    centre = vertex(site)
    data = {}
    for m in models:
        if m != 'n':
            def field(key):
                return read(m, root=site, centre=centre, field=key).astype(float)
            seed = field('ic_deltab')
            velocity = np.stack([field('ic_velb'+axis) for axis in 'xyz'])
            assert np.isfinite(velocity).all() and seed.min() > -1
            data[m+'_ic'] = (seed, velocity)
        epoch, delta, v = snapshot(m, 1, 8, root=Path(site, m), centre=centre, velocity=True)
        np.testing.assert_allclose(epoch, target, rtol=1e-10, atol=0)
        data[m] = (delta, v)
    rows = []
    for r in radii:
        for order in (8, 16):
            geom = geometry(r, order)
            result = {key: profile(*value, geom) for key, value in data.items()}
            for m in models:
                seed = result[('q' if m == 'n' else m)+'_ic']
                result[m]['change_kms'] = result[m]['inward_kms'] - seed['inward_kms']
                result[m]['change_excess'] = result[m]['excess'] - seed['excess']
            ref = reference[site]['radii'][str(r)]['fine' if order == 16 else 'coarse']
            for key in result.keys() & ref.keys():
                np.testing.assert_allclose(result[key]['excess'], ref[key]['excess'],
                                           rtol=1e-9, atol=1e-17)
            row = dict(site=site, centre=centre.tolist(), radius_ckpc_h=r*dx,
                       order=order, profiles=result)
            if 'n' in result:
                row['q_minus_n_inward_kms'] = result['q']['inward_kms'] - result['n']['inward_kms']
            rows.append(row)
            del geom
    return rows


if __name__ == '__main__':
    control()
    models = Path('mode.txt').read_text().strip()
    assert models in ('q', 'qnl')
    ref = json.loads(Path('reference.json').read_text())
    rows = [row for site in sites for row in process(site, models, ref)]
    print(json.dumps(dict(initial_a=.01, final_a=target, rows=rows), allow_nan=False, indent=2))
