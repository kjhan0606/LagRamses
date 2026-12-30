"""Distinguish angular momentum from large-scale rotation of the advected G451 gas."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_tracer_flow import initial, evolved, rate


class Moments:
    """Mass moments of piecewise constant velocities in proper kpc and km/s."""

    def __init__(self):
        self.raw = np.zeros((7, 7))
        self.in_cell = self.negative = self.outside = 0.
        self.count = 0

    def add(self, r, v, w, side, length):
        if not len(w):
            return
        values = np.column_stack((np.ones(len(r)), r, v))
        self.raw += (values.T*w) @ values
        self.in_cell += w.sum()*side**2/12
        self.negative -= w[w < 0].sum()
        self.outside += abs(w[np.max(abs(r), axis=1) > .25*length]).sum()
        self.count += len(w)

    def fit(self, hubble, centres=False):
        mass = self.raw[0, 0]
        assert mass > 0 and self.negative < 1.e-12*mass and self.outside < 1.e-12*mass
        mean = self.raw[0, 1:]/mass
        cov = self.raw[1:, 1:]/mass - np.outer(mean, mean)
        cov = .5*(cov+cov.T)
        c = cov[:3, :3].copy()
        if not centres:
            c += self.in_cell/mass*np.eye(3)
        m = cov[3:, :3]
        v2 = np.trace(cov[3:, 3:])
        assert np.isfinite(cov).all() and v2 > 0 and hubble > 0
        # Fit v = B r to all velocities after centring both fields.
        lam, u = np.linalg.eigh(c)
        assert lam[0] > 0
        b = np.linalg.solve(c, m.T).T
        shear = .5*(b+b.T) - np.eye(3)*(np.trace(b)/3)
        skew = .5*(b-b.T)
        omega = np.array([skew[2, 1], skew[0, 2], skew[1, 0]])
        # Compare to the best symmetric fit, which can include expansion.
        # For an anisotropic region this differs from simply dropping the skew part.
        sym = u @ ((u.T @ (m+m.T) @ u)/(lam[:, None]+lam[None, :])) @ u.T
        np.testing.assert_allclose(sym @ c + c @ sym, m+m.T, atol=1.e-12, rtol=1.e-10)
        power = lambda mat: np.trace(mat @ c @ mat.T)
        change = power(b-sym)/v2
        full = power(b)/v2
        without = power(sym)/v2
        np.testing.assert_allclose(full-without, change, atol=2.e-12, rtol=1.e-9)
        assert 0 <= change <= full+2.e-12 and full <= 1+2.e-10

        def angular(matrix):
            # matrix[i,j] = <v_i r_j>.
            return np.array([matrix[2,1]-matrix[1,2], matrix[0,2]-matrix[2,0],
                             matrix[1,0]-matrix[0,1]])

        j = angular(m)
        js, jw = angular(shear @ c), angular(skew @ c)
        np.testing.assert_allclose(js+jw, j, atol=1.e-11, rtol=1.e-10)
        np.testing.assert_allclose(jw, (np.trace(c)*np.eye(3)-c) @ omega, atol=1.e-11, rtol=1.e-10)
        mag = np.linalg.norm(j)
        return dict(mass=mass, cells=self.count, rms_proper_kpc=np.sqrt(np.trace(c)),
                    rms_peculiar_kms=np.sqrt(v2), centre_kpc=mean[:3].tolist(),
                    bulk_kms=mean[3:].tolist(), inertia_axis_ratio=np.sqrt(lam[0]/lam[-1]),
                    j_xyz=j.tolist(), j=mag, j_shear=js.tolist(), j_skew=jw.tolist(),
                    shear_projection=js@j/(mag**2) if mag else None,
                    skew_projection=jw@j/(mag**2) if mag else None,
                    specific_j_over_rv=mag/np.sqrt(np.trace(c)*v2),
                    proper_over_H=1+np.trace(m)/(hubble*np.trace(c)),
                    omega_over_H=np.linalg.norm(omega)/hubble,
                    omega_xyz_kms_kpc=omega.tolist(), gradient_kms_kpc=b.tolist(),
                    symmetric_fit=without, full_fit=full, gain=change,
                    negative_mass_fraction=self.negative/mass, outside_fraction=self.outside/mass)


def tests():
    # A curl-free shear can give nonzero angular momentum to an aspherical patch.
    r = np.vstack((np.diag([3.,2.,1.]), -np.diag([3.,2.,1.])))
    s = np.array([[0.,2.,0.],[2.,0.,0.],[0.,0.,0.]])
    w = np.array([[0.,-3.,0.],[3.,0.,0.],[0.,0.,0.]])
    for grad in (s, w, s+w, s + .5*np.eye(3)):
        v = r @ grad.T
        acc = Moments()
        for k in (slice(0,2), slice(2,None)):
            acc.add(r[k]+[1.,2.,3.], v[k]+[11.,-6.,2.], np.ones(6)[k], 0., 40.)
        result = acc.fit(2.)
        np.testing.assert_allclose(result['gradient_kms_kpc'], grad, atol=1.e-12)
        np.testing.assert_allclose(result['j_xyz'], np.cross(r, v).mean(axis=0), atol=1.e-12)
        assert result['j'] > 1.
        if np.array_equal(grad, s):
            assert result['gain'] < 1.e-20
            np.testing.assert_allclose(result['shear_projection'], 1.)
        if np.array_equal(grad, w):
            np.testing.assert_allclose(result['omega_over_H'], 1.5)
            np.testing.assert_allclose(result['skew_projection'], 1.)
        # Independent weighted least squares on six symmetric basis matrices.
        basis = []
        for i in range(3):
            for k in range(i+1):
                a = np.zeros((3,3))
                a[i,k] = a[k,i] = 1.
                basis.append((r @ a).ravel())
        x = np.column_stack(basis)
        residual = v.ravel() - x @ np.linalg.lstsq(x, v.ravel(), rcond=None)[0]
        np.testing.assert_allclose(result['gain'], residual@residual/(v.ravel()@v.ravel()), atol=1.e-12)
    print("PASS shear, rigid motion, expansion, bulk offsets and independent constrained fits", flush=True)


def read(path):
    return json.loads(Path(path).read_text())


def measure(model, epoch, path, prior, spin):
    samples = [Moments(), Moments()]

    def add(x, v, w, width, length, core):
        samples[0].add(x, v, w, width, length)
        if core is not None:
            samples[1].add(x[core], v[core], w[core], width, length)

    if epoch == 'initial':
        a, h, rows = initial(path, model, observe=add)
        samples[1] = samples[0]
    else:
        meta = read(path.parents[1]/'summary.json')
        assert meta['model'] == ('newton_baryons' if model == 'n' else model)
        assert meta['checkpoint_bytes'] == path.stat().st_size
        with h5py.File(path) as f:
            head = f['header'].attrs
            assert head['nstep_coarse'].item() == meta['step']
            assert head['nvar'].item() == (18 if model == 'l' else 19)
            assert head['levelmin'].item() == 8 and head['nlevelmax'].item() == 20
            assert head['nboundary'].item() == 0
            assert f['particles'].attrs['npart_total'].item() == meta['particles']
            assert f['sinks'].attrs['nsink'].item() == meta['sinks']
            if model != 'l':
                assert head['qumond_source_generation'].item() == meta['step']
                assert head['qumond_force_enabled'].item() == int(model == 'q')
        if any(meta[k] for k in ('active_stars','sinks','cumulative_births')):
            return dict(epoch=epoch, model=model, aexp=meta['aexp'], status='source_history',
                        stars=meta['active_stars'], sinks=meta['sinks'], births=meta['cumulative_births'])
        assert meta['particles'] == (51043042 if model == 'l' else 0)
        a, h, rows = evolved(path, model, observe=add)
        key = 'tag_mass_code' if model == 'n' else 'tagged_mass_box'
        np.testing.assert_allclose([a, rows[0,0]], [meta['aexp'], meta[key]], rtol=1.e-9, atol=0)

    result = dict(epoch=epoch, model=model, status='gas', aexp=a, z=1/a-1, H_kms_kpc=h)
    for name, acc, row in zip(('all_tag', 'tag_fraction_ge_099'), samples, rows, strict=True):
        fit = acc.fit(h)
        subset = rate(row, h)
        keys = ['mass', 'rms_proper_kpc', 'proper_over_H']
        np.testing.assert_allclose([fit[k] for k in keys], [subset[k] for k in keys], rtol=1.e-10)
        if (model, epoch) in prior:
            old = prior[model, epoch]
            np.testing.assert_allclose([a, *[fit[k] for k in keys], *fit['bulk_kms']],
                                       [old['aexp'], *[old[name][k] for k in keys], *old[name]['bulk_kms']],
                                       atol=1.e-10, rtol=1.e-10)
        if epoch == 'initial':
            np.testing.assert_allclose(fit['j_xyz'], spin[model], rtol=1.e-9, atol=1.e-11)
        alternate = acc.fit(h, centres=True)
        np.testing.assert_array_equal(fit['j_xyz'], alternate['j_xyz'])
        fit['centre_sample_gain'] = alternate['gain']
        fit['centre_sample_shear_projection'] = alternate['shear_projection']
        result[name] = fit
    return result


def main(folder, mode):
    tests()
    prior = {(m, t['epoch']): t for m, series in read('rates.json').items() for t in series}
    spin = {t['model']: t['tag_j_xyz'] for t in read('moments.json')
            if t['group'] == 'g451' and t['mask'] == 'original'}
    results = []
    points = [line.split() for line in Path('snapshots.txt').read_text().splitlines()]
    if mode == 'history':
        points = [('initial', folder/'l/ic12', folder/'q/ic12'), *points]
    for epoch, left, right in points:
        models = ('n','q') if mode == 'control' else ('l','q')
        pair = []
        for model, src in zip(models, (left,right), strict=True):
            if src == 'q_only':
                continue
            state = measure(model, epoch, Path(src), prior, spin)
            pair.append(state)
            print(epoch, model, state['status'], state['aexp'], flush=True)
        if len(pair) == 2:
            np.testing.assert_allclose(pair[0]['aexp'], pair[1]['aexp'], rtol=1.e-11, atol=0)
        results.extend(pair)
    if mode == 'history':
        assert len(results) == len(prior) and all(t['status'] == 'gas' for t in results)
        assert {(t['model'], t['epoch']) for t in results} == set(prior)
    Path('fits.json').write_text(json.dumps(results, indent=2, allow_nan=False)+'\n')
    keys = ('j','shear_projection','skew_projection','omega_over_H','symmetric_fit','full_fit','gain',
            'specific_j_over_rv','proper_over_H','mass','rms_proper_kpc','rms_peculiar_kms',
            'centre_sample_gain','centre_sample_shear_projection')
    with Path('fits.csv').open('w') as out:
        table = csv.writer(out, lineterminator='\n')
        table.writerow(['epoch','model','z','sample',*keys])
        for t in results:
            if t['status'] == 'gas':
                for name in ('all_tag','tag_fraction_ge_099'):
                    table.writerow([t['epoch'], t['model'], t['z'], name, *[t[name][k] for k in keys]])


if __name__ == '__main__':
    assert not sys.flags.optimize
    main(Path(sys.argv[1]), sys.argv[2])
