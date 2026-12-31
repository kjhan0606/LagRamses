"""Can an isotropic change of growth explain scatter at fixed density and inflow?"""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import fftfreq, rfftfreq, rfftn, irfftn

import g451_translation as t


class BaseGrid:
    """Use the verified leaf restriction before averaging over the footprint."""
    def __init__(self, window):
        self.cells = window.cells

    @staticmethod
    def means(data):
        return data


def shells(shape):
    assert len(set(shape)) == 1
    n = shape[0]
    i = np.rint(fftfreq(n)*n).astype(np.int32)**2
    k = np.rint(rfftfreq(n)*n).astype(np.int32)**2
    index = i[:, None, None]+i[None, :, None]+k[None, None, :]
    # Count both members of each conjugate pair exactly once.
    weight = np.full(len(k), 2.)
    weight[0] = 1.
    if n % 2 == 0:
        weight[-1] = 1.
    return index, weight


def projection(x, y, index, weight):
    """Fit all translations together. Set the unobservable slope of an empty shell to zero."""
    assert x.shape == y.shape and np.isfinite(x).all() and np.isfinite(y).all()
    mx, my = x.mean(), y.mean()
    X, Y = rfftn(x-mx), rfftn(y-my)
    X[0, 0, 0] = Y[0, 0, 0] = 0
    assert index.shape == X.shape

    def group(a):
        return np.bincount(index.ravel(), weights=(weight*a).ravel())/x.size**2

    u, v = group(abs(X)**2), group(abs(Y)**2)
    c = group(X.real*Y.real + X.imag*Y.imag)
    scale = c.sum()/u.sum()
    b = np.divide(c, u, out=np.zeros_like(u), where=u > 0)
    fitted = irfftn(X*b[index], s=x.shape)+my
    power = group(abs(Y-X*b[index])**2)
    constant = my+scale*(x-mx)
    diff2 = np.mean(((y-my)-(x-mx))**2)
    single2 = np.mean((y-constant)**2)
    shell2 = np.mean((y-fitted)**2)
    np.testing.assert_allclose([u.sum(), v.sum(), (u+v-2*c).sum(), power.sum()],
                               [x.var(), y.var(), diff2, shell2], rtol=1.e-9, atol=1.e-24)
    assert shell2 <= single2+1.e-11*v.sum() and single2 <= diff2+1.e-11*v.sum()
    np.testing.assert_allclose([np.mean((y-fitted)*(fitted-my)), np.mean((y-fitted)*(x-mx))],
                               0., atol=1.e-11*max(u.sum(), v.sum()))
    stats = dict(slope=float(scale), correlation=float(c.sum()/np.sqrt(u.sum()*v.sum())),
                 rms_difference=float(np.sqrt(diff2)), rms_one_slope=float(np.sqrt(single2)),
                 rms_shell_fit=float(np.sqrt(shell2)), nonempty_shells=int((u>0).sum()),
                 residual_fraction_one_slope=float(single2/diff2) if diff2 else None,
                 residual_fraction_shell_fit=float(shell2/diff2) if diff2 else None,
                 fundamental_fraction_q=float(v[1]/v.sum()),
                 fundamental_fraction_residual=float(power[1]/power.sum()) if power.sum() else None)
    return stats, constant, fitted, (u, v, c, power, b)


def checks():
    for n in (8, 9):
        index, weight = shells((n,)*3)
        x = np.random.default_rng(n).normal(size=(n,)*3)
        target = irfftn(rfftn(x)*np.cos(index/7), s=x.shape)+3.
        report, _, fit, _ = projection(x, target, index, weight)
        np.testing.assert_allclose(fit, target, atol=3.e-14, rtol=0)
        assert report['rms_one_slope'] > .1
        # Sine in quadrature cannot be matched by a real multiplier.
        s = np.arange(n)[:, None, None]*(2*np.pi/n)
        co = np.broadcast_to(np.cos(s), x.shape)
        si = np.broadcast_to(np.sin(s), x.shape)
        _, a, b, _ = projection(co, 1.5*co+si, index, weight)
        for f in a, b:
            np.testing.assert_allclose(f, 1.5*co, atol=2.e-14, rtol=0)
        # Orthogonal modes at the same wavelength need one common coefficient.
        cy = co.transpose(1, 0, 2)
        _, _, f, _ = projection(co+cy, 2*co+4*cy, index, weight)
        np.testing.assert_allclose(f, 3*(co+cy), atol=3.e-14, rtol=0)
    print('PASS odd/even grids, wavelength filter, quadrature, equal-wavelength directions', flush=True)


def distributions(initial, density, flow, valid, mass, fits, reference):
    fractions = {m: x/initial-1 for m, x in {**mass, **fits}.items()}
    for m in fits:
        fractions['q_minus_'+m] = fractions['q']-fractions[m]
    report = {}
    for width in t.WIDTHS:
        sample = valid & t.close(density, width) & t.close(flow, width)
        measured = {}
        y = fractions['q'][sample]
        for m, field in fractions.items():
            row = t.summary(field, sample)
            if m in mass:
                old = reference[m][str(width)]['density_flux']
                assert old['count'] == row['count'] and old['losing'] == row['losing']
                for key in ['q10', 'median', 'q90', 'mean']:
                    np.testing.assert_allclose(row[key], old[key], atol=2.e-14, rtol=0)
            row.update(width=row['q90']-row['q10'], target=field[t.ZERO],
                       rms=float(np.sqrt(np.mean(field[sample]**2))))
            row['relative_width'] = row['width']/abs(row['median']) if abs(row['median'])>1.e-12 else None
            measured[m] = row
        for m in fits:
            err = measured['q_minus_'+m]
            err['width_over_q_width'] = err['width']/measured['q']['width']
            err['rms_over_q_std'] = err['rms']/y.std()
        report[str(width)] = measured
    return report


def run(seed):
    checks()
    control = t.read('selection.json')
    baseline = t.read('comparison.json')
    assert control['mode'] == 'control' and control['primary_width_sigma'] == 0.05
    reference = control['comparisons']['epoch']['measurements']
    old = np.genfromtxt('parent_cells.csv.gz', delimiter=',', names=True)
    cells = np.column_stack([old['i'+d] for d in 'xyz']).astype(int)
    window = t.Footprint(cells, t.SHAPE)
    assert len(cells) == control['cells'] == 2015
    extent = t.padded_extent(seed, 'q')
    np.testing.assert_array_equal(extent, control['excluded_box_half_open'])
    forbidden = np.zeros(t.SHAPE, dtype=bool)
    forbidden[tuple(slice(lo, hi) for lo, hi in extent.T)] = True
    valid = window.outside(forbidden)
    assert int(valid.sum()) == control['outside'] and not valid[t.ZERO]
    report = dict(initial={}, selection=dict(primary_width=0.05, translations=int(valid.sum())),
                  fit_on_all_periodic_positions=True, independent_test=False)
    initial, density, flow = t.initial(seed, 'q', window, old, valid, report['initial'])
    epoch, q, n = Path('snapshots.txt').read_text().split()
    assert epoch == 'epoch'
    grids, mass = {}, {}
    for m, path in [('q', q), ('n', n)]:
        data, meta = t.gas_grid(Path(path), m, BaseGrid(window), old['q_epoch'] if m=='q' else None)
        assert meta['step']==160 and abs(meta['z']-84.47097823579236)<1.e-9
        mass[m] = window.means(data)
        grids[m] = data/meta['mean']-1
    index, weight = shells(t.SHAPE)
    stats, _, fit, _ = projection(grids['n'], grids['q'], index, weight)
    np.testing.assert_allclose([stats['correlation'], stats['rms_difference']],
                               [baseline['base_grid_correlation'], baseline['rms_base_grid_difference']],
                               atol=1.e-13, rtol=0)
    report['grid'] = stats
    del grids, fit
    fits = {}
    with open('shells.csv', 'x', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(['fit','squared_mode','n_power','q_power','cross','residual_power','slope'])
        for label in ('change','final'):
            base = initial if label == 'change' else 0.
            stats, uniform, radial, table = projection(mass['n']-base, mass['q']-base, index, weight)
            report[label] = stats
            fits[label+'_scalar'] = base+uniform
            fits[label+'_shell'] = base+radial
            # Compact exact shell table for long waves, and a sum for all higher modes.
            for k in np.nonzero(table[0])[0]:
                if k>100: break
                writer.writerow([label, k]+[f[k] for f in table])
            writer.writerow([label,'>100']+[f[101:].sum() for f in table[:4]]+[''])
    report['conditional'] = distributions(initial, density, flow, valid, mass, fits, reference)
    Path('response.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print('PASS independent grid statistics and matched conditional quantiles', flush=True)


if __name__ == '__main__':
    assert __debug__
    run(Path(sys.argv[1]))
