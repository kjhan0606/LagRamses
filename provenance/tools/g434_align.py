"""Check whether enhanced gravity follows the CDM field at a matched expansion factor."""
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from g434_resolve import (A0, EPOCH, N, ZERO, check, leaf_grid, refmap,
                          restrict, rms, source, test, uniform)


def load_newton(path, header):
    with h5py.File(path) as f:
        a = f['header'].attrs
        for k, val in [('qumond_force_enabled', 0), ('qumond_source_generation', 195),
                       ('qumond_previous_step', 194), ('nstep_coarse', 195),
                       ('qumond_sync_schema', 2), ('levelmin', 8), ('nboundary', 0)]:
            assert a[k].item() == val
        for k in ['omega_m', 'omega_b', 'h0', 'aexp']:
            check(a[k].item(), header[k], rtol=1e-11, atol=0)
        check(a['boxlen_ini'].item(), 25., rtol=1e-7, atol=0)
        if 'particles' in f:
            assert f['particles'].attrs['npart_total'].item() == 0
        gas = leaf_grid(f, ZERO, 8, N)
        check(gas.sum(), header['gas_mass_code'], rtol=1e-8, atol=0)
        return gas*N**3


def filtered(x):
    # Project the final acceleration, never the source of the nonlinear solve.
    n = x.shape[-1]
    k2 = np.rint(np.fft.fftfreq(n)*n)**2
    remove = k2[:, None, None]+k2[None, :, None]+k2[None, None, :n//2+1] < 16
    def cut(g):
        y = np.fft.rfftn(g)
        y[remove] = 0
        return np.fft.irfftn(y)
    return np.array([cut(g) for g in x])


def project(rho, coeff, a0):
    grads = uniform(rho, coeff, a0)
    def common(vec):
        return -np.array([restrict(g) if len(g) == N else g for g in vec])
    return [common(v) for v in grads[:2 if a0 else 1]]


def fields(n, l, cdm, q, b, cl, cq):
    def rho(x):
        return restrict(x) if n == 128 else x
    lb, lq = project(rho(l), cl, A0)
    standard, = project(rho(l+cdm), cl, 0.)
    qb, qq = project(rho(q), cq, A0)
    nb, = project(rho(b), cq, 0.)
    return dict(L=standard, Lb=lb, Lq=lq, Q=qq, Qb=qb, N=nb)


def dot(x, y):
    return np.sum(x*y)/x.shape[1]


def measure(v):
    l, lb, lq, q, qb, nb = (v[k] for k in ['L','Lb','Lq','Q','Qb','N'])
    def cos(a, b):
        return dot(a, b)/(rms(a)*rms(b))
    error = q-l
    fixed = lq-l
    changed = q-lq
    norm2 = dot(error, error)
    return dict(rms_L=rms(l), rms_Lb=rms(lb), rms_Lq=rms(lq),
                rms_Q=rms(q), rms_Qb=rms(qb), rms_N=rms(nb),
                cos_Lq_L=cos(lq, l), cos_Q_L=cos(q, l),
                cos_excess_CDM=cos(lq-lb, l-lb),
                excess_over_CDM=rms(lq-lb)/rms(l-lb),
                fixed_over_L=rms(fixed)/rms(l), evolved_over_L=rms(error)/rms(l),
                fixed_projection=dot(error, fixed)/norm2,
                changed_projection=dot(error, changed)/norm2,
                gain_fixed=1-dot(fixed, fixed)/dot(l-lb, l-lb),
                gain_evolved=1-norm2/dot(l-nb, l-nb),
                gain_Q_field_only=1-norm2/dot(l-qb, l-qb))


def tests():
    test()
    x = np.arange(16)*2*np.pi/16
    signal = np.broadcast_to(np.sin(4*x), (3,16,16,16))
    check(filtered(signal+1+np.cos(3*x)), signal, atol=1.e-13)
    a = np.array([[1., -1.], [0., 0.], [0., 0.]])
    trial = measure(dict(L=2*a, Lb=a, Lq=2*a, Q=-a, Qb=-a/2, N=-a/2))
    check([trial[k] for k in ('cos_Lq_L', 'cos_Q_L', 'gain_fixed', 'gain_evolved',
                               'fixed_projection','changed_projection')], [1,-1,1,-.44,0,1])


def main():
    tests()
    reference = json.loads(Path('fields.json').read_text())
    thermal = json.loads(Path('thermal.json').read_text())
    mask, reg = refmap(Path('mask'))
    common = restrict(mask.astype(bool)) == 1
    assert common.sum() == reference['complete_octets'] == 1625
    coords = np.argwhere(common)
    offsets = np.loadtxt('positions.tsv')[:, :4].astype(int)
    np.testing.assert_array_equal(offsets[:, :3], np.indices((8,)*3).reshape(3, -1).T*32)
    all_coords = np.argwhere(mask)
    np.testing.assert_array_equal(offsets[:, 3],
        [mask[tuple(((all_coords+s[:3]) % N).T)].sum() for s in offsets])
    paths = [Path(Path(name+'.txt').read_text().strip()) for name in ('lcdm','mond','newton')]
    l, dark, hl = source(paths[0], mask.astype(bool), thermal['LCDM'], False)
    q, _, hq = source(paths[1], mask.astype(bool), thermal['QUMOND'], True)
    assert hl['step']==62 and hq['step']==195
    b = load_newton(paths[2], hq)
    out = []
    for n, key in ((128,'coarse'), (256,'fine')):
        f = fields(n, l, dark, q, b, hl['poisson_scale_m_s2'], hq['poisson_scale_m_s2'])
        for tag, name in dict(L='L_gas_plus_cdm_newton', Lq='L_gas_qumond',
                              Lb='L_gas_newton', Q='Q_gas_qumond', Qb='Q_gas_newton').items():
            match = reference['fields'][name][key]
            check(rms(f[tag][:, common]), match['rms'], rtol=1e-10, atol=0)
            check(f[tag][:, common].mean(axis=1), match['mean'], rtol=1e-10, atol=1e-24)
        for cut in [0,4]:
            if cut:
                f = {k:filtered(x) for k,x in f.items()}
            for i, (x,y,z,overlap) in enumerate(offsets):
                ix = (slice(None), *(((coords+[x//2,y//2,z//2]) % 128).T))
                u = {k:g[ix] for k,g in f.items()}
                for center in (0,1):
                    if center:
                        u = {k:v-v.mean(axis=1,keepdims=True) for k,v in u.items()}
                    row = measure(u)
                    check(row['fixed_projection']+row['changed_projection'],1.,atol=1e-12,rtol=0)
                    assert np.isfinite(list(row.values())).all()
                    out.append(dict(n=n, cut=cut, center=center, window=i, overlap=overlap, **row))
    assert len(out) == 4096
    summary = []
    for row in out:
        if row['window']:
            continue
        subset = [r for r in out if not r['overlap'] and
                  all(r[k]==row[k] for k in ('n','cut','center'))]
        assert len(subset)==509
        pairs = dict(row)
        for k in ('gain_fixed','gain_evolved','gain_Q_field_only','cos_Q_L','cos_excess_CDM'):
            values = np.array([r[k] for r in subset])
            pairs[k+'_median'] = np.median(values)
            pairs[k+'_positive'] = int((values>0).sum())
        summary.append(pairs)
    for name, rows in [('windows',out),('summary',summary)]:
        with open(name+'.csv','x') as f:
            w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)


if __name__=='__main__':
    main()
