"""Measure paired full-ring response, with independent pressure and velocity diagnostics."""
import argparse
import json
from pathlib import Path

import numpy as np

from ddo52_field_pair import MODELS, tracer
from ddo52_fixed_field import PRIMARY, contrast
from ddo52_hi_refit import RADII, PUBLISHED_ANGLES, load_rings, pressure_support, read_fit_stage

COMMON = ('weighting', 'seed', 'noise_sha256', 'response', 'radial_kms', 'cutoff_arcsec',
          'sigma_kms', 'scale_arcsec', 'core', 'angles_deg')


def curvature(v2):
    selected = np.isin(RADII, PRIMARY)
    return contrast(RADII[selected], v2[selected]/RADII[selected])


def recover(folder, truth):
    fit = folder/'fit'
    if (fit/'rings_final2.txt').exists():
        raise ValueError('Expected single-stage fit')
    speed, sigma, inc, pa, good = read_fit_stage(fit/'rings_final1.txt')
    np.testing.assert_allclose(inc[good], PUBLISHED_ANGLES[0], atol=0.002, rtol=0)
    np.testing.assert_allclose(pa[good], PUBLISHED_ANGLES[1], atol=0.002, rtol=0)
    result = dict(missing_arcsec=RADII[~good].tolist(),
                  rotation_kms=[float(x) if ok else None for x,ok in zip(speed,good)],
                  dispersion_kms=[float(x) if ok else None for x,ok in zip(sigma,good)],
                  force_dex=truth['force_dex']['full_ring'],
                  streaming_dex=truth['streaming_dex']['full_ring'],
                  refit_dex=None, known_pressure_dex=None, estimated_pressure_dex=None)
    if not good.all():
        result['status'] = 'incomplete_rings'
        return result
    result['refit_dex'] = curvature(speed**2)
    _, drift = tracer(RADII,truth['sigma_kms'],truth['scale_arcsec'],truth['core'])
    result['known_pressure_dex'] = curvature(speed**2+drift)
    try:
        density = load_rings(fit/'densprof.txt',(0,9),0)[:,1]
        estimated, diagnostic = pressure_support(RADII,density,sigma)
    except (ValueError, OSError, AssertionError) as exc:
        result.update(status='pressure_unavailable', reason=str(exc))
        return result
    result['pressure'] = diagnostic
    if diagnostic['at_parameter_bound']:
        result['status'] = 'pressure_at_bound'
        return result
    result.update(status='complete', estimated_pressure_dex=curvature(speed**2+estimated))
    return result


def evaluate(root):
    truth = {m: json.loads((root/m/'cube_input.json').read_text())['injection'] for m in MODELS}
    common = {key:truth[MODELS[0]][key] for key in COMMON}
    if tuple(common['angles_deg']) != PUBLISHED_ANGLES:
        raise ValueError('Incorrect injection geometry')
    params = None
    results = {}
    for model, spec in truth.items():
        if spec['model'] != model or any(spec[key] != common[key] for key in COMMON):
            raise ValueError('Unmatched injections')
        folder = root/model
        lines = (folder/'natural.par').read_text().splitlines()
        if lines[:2] != [f'FITSFILE {folder.resolve()}/natural_crop.fits',
                         f'OUTFOLDER {folder.resolve()}/fit']:
            raise ValueError('Wrong fit input or output')
        if params is not None and lines[2:] != params:
            raise ValueError('Unmatched fit parameters')
        params = lines[2:]
        results[model] = recover(folder,spec)
    nfw = compare(results['qumond'], results['nfw_plus_baryons'])
    local = compare(results['qumond'], results['local_vector'])
    nfw['qumond_minus_nfw'] = nfw.pop('qumond_minus_control')
    local['qumond_minus_local'] = local.pop('qumond_minus_control')
    return dict(common=common, models=results, local_control=local, **nfw)


def compare(q, n):
    gaps = {}
    for key in ('force_dex','streaming_dex','refit_dex','known_pressure_dex','estimated_pressure_dex'):
        gaps[key] = None if q[key] is None or n[key] is None else q[key]-n[key]
    def difference(a,b):
        return None if gaps[a] is None or gaps[b] is None else gaps[a]-gaps[b]
    injected, recovered = gaps['force_dex'], gaps['estimated_pressure_dex']
    flag = None
    if recovered is not None and injected is not None and abs(injected)>1e-12:
        flag = recovered*injected <= 0 or abs(recovered-injected) >= abs(injected)
    return dict(qumond_minus_control=gaps, transfer_warning=flag,
                fit_shift_dex=difference('refit_dex','streaming_dex'),
                pressure_estimator_shift_dex=difference('estimated_pressure_dex','known_pressure_dex'),
                net_shift_dex=difference('estimated_pressure_dex','force_dex'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    print(json.dumps(evaluate(args.root),indent=2,allow_nan=False))
