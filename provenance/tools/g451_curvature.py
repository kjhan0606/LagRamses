"""Initial density curvature versus the first controlled G451 gas pair."""
from pathlib import Path
import json
import sys

import h5py
import numpy as np
from scipy.fft import fftn, ifftn
from scipy.ndimage import map_coordinates

import g451_translation as t
import g451_wave_pair as wp
import zoom_paired_ages as ages
from peak_uniform_force import forces
from ramses_snapshot_units import M_PER_KPC, physical_units

A0 = 1.2e-10
AI = .01


def constants(path):
    m = ages.read_info(path.with_name('info_00001.txt'))
    with h5py.File(path, 'r') as f:
        hd = f['header'].attrs
        a, h, om, size = [hd[k].item() for k in ('aexp', 'h0', 'omega_m', 'boxlen_ini')]
    np.testing.assert_allclose(size, 25., rtol=1.e-6, atol=0.)
    u = physical_units(path, a, size, h, om)
    li = u.box_kpc*M_PER_KPC*(AI/a)
    ti = u.time_seconds*(AI/a)**2
    myr = ages.elapsed_myr(a, h, m['omega_m'], m['omega_l'], m['omega_k'])
    # Use the numerical length convention used in the simulation in both factors.
    dt = myr*1.e6*365.25*86400*(ti/AI**2)/(M_PER_KPC/h)
    return dict(box_mpc_h=size, initial_length_m=li, initial_time_unit_s=ti, elapsed_myr=myr,
                model_seconds=dt, a0_m_s2=A0, unit_acceleration=li/ti**2,
                rhs_factor=1.5*t.OM['q']*AI*li/ti**2/A0, factor=.5*dt**2*A0/li)


def minus_divergence(rho, g):
    out = np.zeros_like(rho)
    for i in range(3):
        out += t.contribution(rho*g[i], i)*len(rho)
    assert abs(out.sum()) < 1.e-12*abs(out).sum()
    return out


def tests():
    n = 16
    x = (np.arange(n)+.5)*2*np.pi/n
    wave = np.broadcast_to(np.cos(x)[:, None, None], (n,)*3)
    gn, gq, _, _ = forces(wave, 1.)
    got = minus_divergence(np.ones_like(wave), gn)
    np.testing.assert_allclose(got, wave*np.cos(np.pi/n)**2, atol=1.e-13, rtol=0)
    # Reflection symmetry about the x axis and superposition in the free-fall frame.
    gx, gp, _, _ = forces(wave, 1., external=[0., .01, 0.])
    gy, gm, _, _ = forces(wave, 1., external=[0., 0., -.01])
    np.testing.assert_array_equal(gn, gx)
    np.testing.assert_array_equal(gn, gy)
    np.testing.assert_allclose(gp, gm, atol=1.e-13, rtol=0)
    assert abs(gp-gq).max() > 1.e-6
    print('PASS plane wave, sign of compression, transverse symmetry and Newtonian control',
          flush=True)


def compare(y, p, mask, reference):
    measured = t.summary(y, mask)
    assert measured['count'] == reference['count'] and measured['losing'] == reference['losing']
    for key in ['q10', 'median', 'q90', 'mean']:
        np.testing.assert_allclose(measured[key], reference[key], atol=2.e-14, rtol=0)
    actual, predicted = y[mask], p[mask]
    diff = predicted-actual
    lo, hi = np.quantile(diff, [.1, .9])
    rms = np.sqrt(np.mean(diff**2))
    return dict(n=len(diff), actual=measured, predicted=t.summary(p, mask),
                actual_std=actual.std(), predicted_std=predicted.std(), mean_error=diff.mean(),
                rms_error=rms, rms_over_actual_rms=rms/np.sqrt(np.mean(actual**2)),
                rms_over_actual_std=rms/actual.std(), centered_ratio=diff.std()/actual.std(),
                error_width_ratio=(hi-lo)/(measured['q90']-measured['q10']),
                correlation=np.corrcoef(actual, predicted)[0, 1],
                same_sign=int((actual*predicted>0).sum()))


def geometry(gn, delta, cells, designated=None):
    n = len(delta)
    coords = ((cells+.5)*n/t.N-.5).T
    def sample(v):
        return map_coordinates(v, coords, order=1, mode='grid-wrap')
    w = 1.+sample(delta)
    g = np.stack([sample(v) for v in gn], axis=1)
    b = np.average(g, axis=0, weights=w)
    strength = np.linalg.norm(b)
    bdir = b/strength
    assert np.ptp(cells, axis=0).max() < t.N/2
    x = (cells-np.average(cells, axis=0, weights=w))/t.N
    gradient = np.linalg.lstsq(x*np.sqrt(w[:, None]), (g-b)*np.sqrt(w[:, None]), rcond=None)[0].T
    tide = .5*(gradient+gradient.T)-np.eye(3)*gradient.trace()/3
    vals, vec = np.linalg.eigh(tide)
    axis = vec[:, -1]
    axis *= np.sign(axis[np.argmax(abs(axis))])
    if designated is not None:
        axis = np.array(designated['reference_axis'])
        strength = designated['applied_in_a0']
    e1 = axis-axis.dot(bdir)*bdir
    projection = np.linalg.norm(e1)
    assert projection > 1.e-4
    e1 /= projection
    e2 = np.cross(bdir, e1)
    directions = np.stack([e1, -e1, e2, -e2])*strength
    total = np.linalg.norm(b+directions, axis=1)
    np.testing.assert_allclose(total, np.hypot(np.linalg.norm(b), strength), rtol=1.e-12, atol=0.)
    info = dict(b_in_a0=b.tolist(), applied_in_a0=strength, total_in_a0=total.tolist(),
                tide_eigenvalues=vals.tolist(), reference_axis=axis.tolist(), projection=projection,
                e1=e1.tolist(), e2=e2.tolist())
    if designated is not None:
        for v, name in [(e1, 'e1'), (e2, 'e2')]:
            info[name+'_change_deg'] = np.rad2deg(np.arccos(np.clip(v@designated[name], -1., 1.)))
    return directions, info


def solve(delta, c, cells, mean, reference=None, window=None):
    rhs = (delta-delta.mean())*c['rhs_factor']
    gn, gq, en, eq = forces(rhs, 1.)
    measured = dict(poisson_errors=[[en, eq]])
    for label, field in [('newton', gn), ('qumond', gq)]:
        measured[label+'_rms'] = np.sqrt(sum((v*v).mean() for v in field))*A0/c['unit_acceleration']
    del field
    directions, orient = geometry(gn, delta, cells, reference)
    measured['orientation'] = orient
    def curvature(q):
        return minus_divergence(1.+delta, q-gn)*c['factor']
    p = curvature(gq)
    del gq
    norm = 1.+mean(delta)
    measured['base'] = mean(p)/norm
    translated = window.means(p) if window is not None else None
    del p
    vals = []
    for v in directions:
        same, q, en, eq = forces(rhs, 1., external=v)
        np.testing.assert_array_equal(gn, same)
        del same
        measured['poisson_errors'].append([en, eq])
        vals.append(mean(curvature(q))/norm)
        del q
    a, b, d, e = vals
    measured.update(plus_e1=a, minus_e1=b, plus_e2=d, minus_e2=e, D=a-d,
                    reverse=b-e, even=.5*((a-d)+(b-e)), odd=.5*((a-d)-(b-e)),
                    D_over_base=(a-d)/measured['base'], newton_D=0.)
    print('PASS', len(delta), 'base', measured['base'], 'D', a-d, 'even', measured['even'],
          'odd', measured['odd'], flush=True)
    return measured, translated


def restricted(seed, cells, c, chosen):
    j, k2, fields, _ = wp.get_modes(seed)
    axes = np.ix_(j, j, j)
    selector = k2 <= 32**2
    aperture = np.zeros(t.SHAPE)
    aperture[tuple(cells.T)] = 1.
    kernel = fftn(aperture)[axes].conj()*selector/len(cells)
    del aperture
    rows = {}
    for label in ('original', 'extended'):
        coef = wp.waves(fields[label][0], j, k2, 32)
        for level in (7, 8):
            n = 2**level
            phase = np.exp(2j*np.pi*sum(axes)*(.5/n-.5/t.N))
            modes = np.zeros((n,)*3, complex)
            modes[axes] = coef*phase
            delta = ifftn(modes, norm='forward').real.copy()
            del modes
            assert np.min(delta)>-.99
            check = next(wp.planes(coef, np.zeros(3), (3, 3, 3), level)).T
            np.testing.assert_allclose(delta[:3,:3,:3], check, rtol=0., atol=1.e-15)
            def mean(data):
                value = (fftn(data, norm='forward')[axes]*phase.conj()*kernel).sum()
                assert abs(value.imag) < 1.e-15
                return value.real
            np.testing.assert_allclose(mean(delta), (coef*kernel).sum().real, atol=1.e-16, rtol=0.)
            if n==t.N:
                np.testing.assert_allclose(mean(delta), delta[tuple(cells.T)].mean(),
                                           atol=1.e-16, rtol=0.)
            rows[label+'_'+str(n)], _ = solve(delta, c, cells, mean, chosen)
    return rows


def contrasts(fields, full):
    result = {}
    for col in ('base', 'D', 'even', 'odd'):
        a, b, d, e = [fields[k][col] for k in ('original_128', 'original_256',
                                             'extended_128', 'extended_256')]
        mesh = max(abs(a-b), abs(d-e))
        transfer = max(abs(b-e), abs(a-d))
        result[col] = dict(max_grid_shift=mesh, max_transfer_shift=transfer,
                           max_pair_shift=max(a,b,d,e)-min(a,b,d,e),
                           full_minus_original_256=full[col]-b,
                           same_sign=bool(np.all(np.array([a,b,d,e])*b>0.)),
                           min_abs_signal=min(abs(a),abs(b),abs(d),abs(e)),
                           stable=bool(min(abs(a),abs(b),abs(d),abs(e))>max(mesh,transfer)
                                       and np.all(np.array([a,b,d,e])*b>0.)))
    return result


def run(seed):
    tests()
    control = t.read('selection.json')
    assert control['mode']=='control' and control['primary_width_sigma']==.05
    actual = control['comparisons']['epoch']['measurements']['q_minus_n']
    old = np.genfromtxt('parent_cells.csv.gz', delimiter=',', names=True)
    cells = np.column_stack([old['i'+d] for d in 'xyz']).astype(int)
    window = t.Footprint(cells, t.SHAPE)
    assert len(cells)==control['cells']==2015
    extent = t.padded_extent(seed, 'q')
    np.testing.assert_array_equal(extent, control['excluded_box_half_open'])
    forbidden = np.zeros(t.SHAPE, dtype=bool)
    forbidden[tuple(slice(lo, hi) for lo, hi in extent.T)] = True
    valid = window.outside(forbidden)
    assert int(valid.sum())==control['outside'] and not valid[t.ZERO]
    report = dict(initial={}, primary_width=.05, z_initial=99, independent=False)
    initial, density, flow = t.initial(seed, 'q', window, old, valid, report['initial'])
    epoch, q, n = Path('snapshots.txt').read_text().split()
    assert epoch=='epoch'
    c = report['constants'] = constants(Path(q))
    for key, value in constants(Path(n)).items():
        np.testing.assert_allclose(c[key], value, rtol=1.e-11, atol=0.)
    raw, org = t.grid(seed/'q/ics/level_008/ic_deltab', 99, 8, omega_m=t.OM['q'])
    assert not org.any()
    delta = raw.T.astype(float)
    full, p = solve(delta, c, cells, lambda v: v[tuple(cells.T)].mean(), window=window)
    del delta, raw
    report['full'] = full
    native = t.read('gravity.json')['records'][0]
    report['uniform_to_AMR_initial_rms'] = {k:full[k]/native[k]
                                            for k in ['newton_rms', 'qumond_rms']}
    p /= initial
    y = np.zeros(t.SHAPE)
    for model, path, sign in [('q', q, 1.), ('n', n, -1.)]:
        x, meta = t.gas_grid(Path(path), model, window, old['q_epoch'] if model=='q' else None)
        assert meta['step']==160 and abs(meta['z']-84.47097823579236)<1.e-9
        y += sign*(x/initial-1.)
        del x
    np.testing.assert_allclose(y[t.ZERO], actual['target'], atol=2.e-14, rtol=0.)
    report['z_final'] = meta['z']
    report['target'] = dict(measured=y[t.ZERO], predicted=p[t.ZERO], ratio=p[t.ZERO]/y[t.ZERO])
    report['conditional'] = {}
    for w in t.WIDTHS:
        mask = valid & t.close(density, w) & t.close(flow, w)
        report['conditional'][str(w)] = compare(y, p, mask, actual[str(w)]['density_flux'])
    print('PASS same positions, step and matched changes,', report['target'], flush=True)
    del initial, y, p, density, flow, window, valid, mask, forbidden
    report['low_modes'] = restricted(seed, cells, c, full['orientation'])
    report['sensitivities'] = contrasts(report['low_modes'], full)
    Path('response.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print('PASS matched phase, parent coordinates and wave cutoff', flush=True)


if __name__ == '__main__':
    assert __debug__
    run(Path(sys.argv[1]))
