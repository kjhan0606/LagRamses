"""Check a reconstruction at a withheld intermediate output and measure volume through z=71."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

import peak_path as path
from peak_path import gas


def segment(fields, i, j, kind):
    _, v0, a0, t0 = fields[i]
    _, v1, a1, t1 = fields[j]
    return path.coefficients(v0, v1, a0, a1, t1['time']-t0['time'], kind)


def rms(v):
    return np.sqrt(np.mean(np.sum(v*v, axis=0)))


def evaluate(branch, centre, ref, old):
    fields = [path.endpoint(branch+str(i), centre, i, ref[i]) for i in (0, 1)]
    (rho, v, g, p), last = gas.read(branch+'2', centre, 2, primitives=True)
    adv, pressure = gas.hydro(rho, v, p, 4, gas.DX)
    fields.append((gas.core(rho), gas.core(v), gas.core(g)+adv+pressure, last))
    t0, t1, t2 = [x[3]['time'] for x in fields]
    dt = t2-t0
    fraction = (t1-t0)/dt
    assert 0 < fraction < 1 and last['omega'] == ref[1]['omega']
    if branch != 'l':
        np.testing.assert_allclose(dt, 312*.0425, rtol=1.e-11)
    ratio = last['a']/ref[0]['a']
    np.testing.assert_allclose(ratio, last['dx_kpc']/ref[0]['dx_kpc'], rtol=1.e-12)
    x = path.lattice(36)
    start = gas.core(x)
    initial = path.sample(fields[0][0], start)
    rows = []
    for kind in ('linear', 'hermite'):
        coeff = segment(fields, 0, 2, kind)
        predicted = sum(fraction**i*term for i, term in enumerate(coeff))*gas.DX/dt
        residual = (predicted-fields[1][1])*ref[1]['vunit_ms']
        # Compare the same starting points, including the displacement
        # before the second interval in the two-piece reconstruction.
        midpoint = path.transport(x, segment(fields, 0, 1, kind), 4)
        piece = path.transport(midpoint, segment(fields, 1, 2, kind), 4)
        single = path.transport(x, coeff, 8)
        direct_mid = path.transport(x, tuple(c*fraction**(i+1) for i,c in enumerate(coeff)), 4)
        dets = [np.linalg.det(path.deformation(q, 4)) for q in (midpoint, piece, single, direct_mid)]
        assert min(d.min() for d in dets) > 0
        defect = path.sample(fields[2][0], gas.core(piece))*dets[1]/initial-1
        for radius in (8, 16):
            mask = (start**2).sum(axis=0) < radius**2
            m, p2, p1, held = [d[mask].mean() for d in dets]
            previous, = [r for r in old if r['branch']==branch and int(r['radius'])==radius
                         and r['method']==kind and int(r['steps'])==4]
            np.testing.assert_allclose(m-1, float(previous['comoving_change']), atol=2.e-12, rtol=0)
            assert mask.sum() == int(previous['samples'])
            sel = tuple(np.asarray(start[:, mask]+39.5, dtype=int))
            err = residual[(slice(None),)+sel]
            actual = fields[1][1][(slice(None),)+sel]*ref[1]['vunit_ms']
            weight = initial[mask]/initial[mask].sum()
            rows.append(dict(branch=branch, method=kind, radius=radius,
                velocity_error_ms=rms(err), centred_error_ms=rms(err-err.mean(axis=1, keepdims=True)),
                centred_signal_ms=rms(actual-actual.mean(axis=1, keepdims=True)),
                first_volume=m-1, withheld_first_volume=held-1,
                two_intervals=p2-1, one_interval=p1-1, split_minus_single=p2-p1,
                second_volume=p2/m-1, physical_change=p2*ratio**3-1,
                mass_error=weight@defect[mask], rms_mass_error=np.sqrt(weight@(defect[mask]**2)),
                path_difference_cells=rms(gas.core(piece-single)[:,mask])))
    return rows, last


if __name__ == '__main__':
    path.test()
    site, models = sys.argv[1:]
    ref = json.loads(Path('prior.json').read_text())
    assert ref['site'] == site and models in ('n','ql')
    centre = np.array(ref['centre'])
    with open('prior.csv') as f:
        old = list(csv.DictReader(f))
    report = dict(site=site, models=models, last={})
    with open('check.csv', 'x') as stream:
        for model in models:
            rows, report['last'][model] = evaluate(model, centre, ref['inputs'][model], old)
            if model == models[0]:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
                writer.writeheader()
            for row in rows:
                assert all(np.isfinite(x) for x in row.values() if not isinstance(x, str))
                writer.writerow(row)
    Path('summary.json').write_text(json.dumps(report, allow_nan=False, indent=2)+'\n')
