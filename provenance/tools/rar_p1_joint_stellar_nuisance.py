"""NGC 7793 fixed-ring separation with stellar and halo sensitivities.

This is a local Gaussian sensitivity, not a model evidence or a posterior.
The QUMOND response is solved again at every stellar normalization. The
selection, geometry, gas, ring covariance and NFW functional form stay fixed.
"""
from pathlib import Path
import json
import numpy as np

from ngc2403_fr02_periodic_boxes import solve_disc
from rar_ring_projection import maps, nfw
from rar_p1_halo_nuisance import project


def read(path):
    return json.loads(Path(path).read_text())


def main():
    group, = [g for g in read('rings.json') if g['galaxy'] == 'NGC7793']
    r, w, speed, err = (np.asarray(group[key], dtype=float) for key in
                         ('r_kpc', 'rows', 'speed_kms', 'sigma_kms'))
    assert len(r) == 12 and w.shape == (6, 12)
    calibration = read('calibration.json')['photometry']['integral']
    lo, mid, hi = calibration['mass_msun']
    halo_width = (np.log10(hi) - np.log10(lo)) / 2
    contract = read('source_contract.json')
    contract['stellar_mass_to_light'] = contract['stellar_ml']
    stars, gas = (np.loadtxt(name + '_profile_code.dat', skiprows=1)
                  for name in ('star', 'hi'))
    archived = read('profiles.json')
    # Exact nonlinear offsets check the useful range of the local derivative.
    offsets = (-.1, -.01, -.005, 0., .005, .01, .1)
    fields = []
    results = []
    for mesh in (256, 512):
        expected, = [x for x in archived if x['box_kpc'] == 64 and x['mesh'] == mesh]
        computed = {}
        for offset in offsets:
            ml = .5 * 10**offset
            masses, vb, q = solve_disc(stars, gas, contract, ml, mesh//2, r,
                                       3.8707679655184575e15, 4, dx=1/mesh)
            b = vb * vb
            gap, _, _, _, _, _ = nfw(r, b, q, mid, 0.)
            model_n = np.log10(q*q) - gap
            model_q = np.log10(q*q)
            computed[offset] = (b, q, model_n, model_q, gap)
            fields.append(dict(mesh=mesh, ml=ml, offset_dex=offset,
                               stellar_mass_msun=masses[0], gas_mass_msun=masses[1],
                               baryon_kms2=b.tolist(), qumond_kms=q.tolist()))
        b, q, n0, q0, gap0 = computed[0.]
        np.testing.assert_allclose(b, expected['baryon_kms2'], rtol=1e-8)
        np.testing.assert_allclose(q, expected['qumond_kms'], rtol=1e-8)
        def derivative(index, step):
            return (computed[step][index] - computed[-step][index]) / (2 * step)
        for index in (2, 3, 4):
            np.testing.assert_allclose(derivative(index, .01), derivative(index, .005),
                                       rtol=2e-3, atol=1e-5)
        d_n, d_q, d_gap = (derivative(i, .005) for i in (2, 3, 4))
        np.testing.assert_allclose(d_q-d_n, d_gap, rtol=1e-8, atol=1e-10)
        nonlinear = {}
        for off in (-.1, .1):
            diff = computed[off][4] - gap0 - off*d_gap
            nonlinear[str(off)] = dict(rms_dex=float(np.sqrt(np.mean(diff*diff))),
                                       max_abs_dex=float(np.max(np.abs(diff))))
        step=1e-4
        dm = (nfw(r,b,q,mid*10**step,0)[0] - nfw(r,b,q,mid*10**-step,0)[0])/(2*step)
        dc = (nfw(r,b,q,mid,step)[0] - nfw(r,b,q,mid,-step)[0])/(2*step)
        # The sign of each column is irrelevant for symmetric Gaussian priors.
        scenarios = {
            'fixed': (np.empty((len(r),0)), np.array([])),
            'halo_only': (np.column_stack([dm,dc]), np.array([halo_width,.11])),
            'shared_ml_halo': (np.column_stack([dm,dc,d_gap]), np.array([halo_width,.11,.1])),
            'separate_ml_halo': (np.column_stack([dm,dc,d_q,-d_n]), np.array([halo_width,.11,.1,.1])),
        }
        sigma = 2*err/(speed*np.log(10))
        for covname, corr in [('diagonal',np.eye(len(r))),
                              ('exponential_1kpc',np.exp(-abs(r[:,None]-r)))]:
            cov = np.outer(sigma,sigma)*corr
            for name, (design, widths) in scenarios.items():
                effective_cov = cov + (design*widths) @ (design*widths).T
                hats, norm, _, bend, residual = maps(r,w,effective_cov)
                shape = float(norm(gap0-hats[0]@gap0))
                bending = float(np.linalg.norm(bend@gap0))
                quadratic = float(np.linalg.norm(residual@gap0))
                if not 0 <= bending <= quadratic + 1e-9 <= shape + 1e-9:
                    raise ValueError('Projection ordering failed')
                # Check against profiling the same linear Gaussian penalties.
                hbase, _, _, bbase, rbase = maps(r,w,cov)
                whiten = np.linalg.solve(np.linalg.cholesky(cov), np.eye(len(r)))
                ops = {'shape':whiten@(np.eye(len(r))-hbase[0]),
                       'bend':bbase, 'residual':rbase}
                for key, expected_distance in [('shape',shape),('bend',bending),('residual',quadratic)]:
                    op = ops[key]
                    actual = np.linalg.norm(op@gap0) if not len(widths) else project(op@gap0,op@design,widths)[0]
                    np.testing.assert_allclose(actual,expected_distance,rtol=1e-8,atol=1e-10)
                results.append(dict(mesh=mesh,covariance=covname,scenario=name,
                                    shape=shape,bend=bending,residual=quadratic,
                                    bend_fraction=(bending/shape)**2,
                                    nonlinear_shared_ml=nonlinear))
    for filename, data in [('fields.json',fields), ('results.json',results)]:
        with Path(filename).open('x') as fp:
            json.dump(data,fp,indent=2,allow_nan=False)
            fp.write('\n')


if __name__ == '__main__':
    main()
