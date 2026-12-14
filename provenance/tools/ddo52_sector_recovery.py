"""Compare opposite major-axis sectors using signed spectral moments of mock cubes."""
import argparse
import json
from pathlib import Path

import numpy as np

from ddo52_field_recovery import COMMON, MODELS
from ddo52_fixed_field import PRIMARY, contrast
from ddo52_mask_support import SYSTEMIC_KMS, spectral_grid

SIDES = {'positive_major_axis': 1, 'negative_major_axis': -1}


def stacked_speed(offset, width, flux, projection, selected):
    """Divide by the signed LOS projection per pixel before averaging by flux."""
    if (flux.shape != (len(offset),len(projection)) or selected.shape != flux.shape
            or not np.isfinite(flux).all() or not np.all((selected == 0) | (selected == 1))
            or np.any(abs(projection) < 0.1) or not np.all(width > 0)):
        raise ValueError('Invalid major-axis spectra')
    weights = np.where(selected, flux, 0.) * width[:,None]
    total = float(weights.sum())
    speed = None
    if total > 0:
        value = float((weights*(offset[:,None]/projection)).sum()/total)
        if np.isfinite(value) and value > 0:
            speed = value
    return dict(speed_kms=speed, signed_flux_sum=total,
                sightlines=len(projection), selected_voxels=int(selected.sum()))


def sectors(radius, cosine, inc, velocity, width, mask, cube):
    # Apply the same window to both sides, masks and models, without selecting by truth.
    keep = abs(velocity-SYSTEMIC_KMS) <= 90
    if not keep.any() or velocity.min() > SYSTEMIC_KMS-90 or velocity.max() < SYSTEMIC_KMS+90:
        raise ValueError('Insufficient spectral coverage')
    result = {}
    for side, sign in SIDES.items():
        rings = []
        for angle in PRIMARY:
            use = ((radius >= angle-4.5) & (radius < angle+4.5)
                   & (sign*cosine >= np.cos(np.pi/6)))
            if not use.any():
                raise ValueError('No sightlines in aperture')
            flux = cube[:,use][keep]
            selected = mask[:,use][keep]
            data = dict(radius_arcsec=angle)
            for key, selection in [('window',np.ones_like(selected)), ('masked',selected)]:
                data[key] = stacked_speed(velocity[keep]-SYSTEMIC_KMS, width[keep], flux,
                                          np.sin(inc)*cosine[use], selection)
            rings.append(data)
        result[side] = dict(rings=rings)
        for key in ('window','masked'):
            v = [row[key]['speed_kms'] for row in rings]
            result[side][key+'_dex'] = (None if None in v else
                contrast(np.asarray(PRIMARY), np.square(v)/np.asarray(PRIMARY)))
    return result


def evaluate(root):
    reports = {}
    common = None
    for model in MODELS:
        folder = root/model
        meta = json.loads((folder/'cube_input.json').read_text())
        truth = meta['injection']
        settings = {k:truth[k] for k in COMMON}
        if model != truth['model'] or (common is not None and settings != common):
            raise ValueError('Unmatched mock pair')
        common = settings
        for grid in spectral_grid(folder,meta):
            reports[model] = sectors(*grid)
        for side in SIDES:
            reports[model][side]['streaming_dex'] = truth['streaming_dex'][side]
    return dict(common=common, models=reports,
                qumond_minus_nfw=compare(reports,'nfw_plus_baryons'),
                qumond_minus_local=compare(reports,'local_vector'))


def compare(reports, control):
    gaps = {}
    for side in SIDES:
        delta = {}
        for key in ('streaming_dex','window_dex','masked_dex'):
            a,b = (reports[m][side][key] for m in ('qumond',control))
            delta[key] = None if a is None or b is None else a-b
        delta['mask_shift_dex'] = (None if None in (delta['window_dex'],delta['masked_dex'])
                                   else delta['masked_dex']-delta['window_dex'])
        gaps[side] = delta
    return gaps


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    args = parser.parse_args()
    print(json.dumps(evaluate(args.root), indent=2, allow_nan=False))
