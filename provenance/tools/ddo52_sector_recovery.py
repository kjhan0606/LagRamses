"""Compare opposite major-axis sectors using signed spectral moments of mock cubes."""
import argparse
import json
from pathlib import Path

import numpy as np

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


def aperture(radius, cosine, angle, sign):
    use = ((radius >= angle-4.5) & (radius < angle+4.5)
           & (sign*cosine >= np.cos(np.pi/6)))
    if not use.any():
        raise ValueError('No sightlines in aperture')
    return use


def projected_curvature(radius, cosine, inc, density, los):
    """Flux-weighted centroid before beam convolution and channel selection."""
    result = {}
    for side, sign in SIDES.items():
        speeds = []
        for angle in PRIMARY:
            use = aperture(radius, cosine, angle, sign)
            v = (los[use]-SYSTEMIC_KMS)/(np.sin(inc)*cosine[use])
            weights = density[use]
            if not np.isfinite(weights).all() or np.any(weights < 0):
                raise ValueError('Invalid tracer surface density')
            speed = np.average(v, weights=weights) if weights.sum() > 0 else None
            if speed is None or not np.isfinite(speed) or speed <= 0:
                break
            speeds.append(speed)
        result[side] = (contrast(np.asarray(PRIMARY), np.square(speeds)/np.asarray(PRIMARY))
                        if len(speeds) == len(PRIMARY) else None)
    return result


def sectors(radius, cosine, inc, velocity, width, mask, cube):
    # Apply the same window to both sides, masks and models, without selecting by truth.
    keep = abs(velocity-SYSTEMIC_KMS) <= 90
    if not keep.any() or velocity.min() > SYSTEMIC_KMS-90 or velocity.max() < SYSTEMIC_KMS+90:
        raise ValueError('Insufficient spectral coverage')
    result = {}
    for side, sign in SIDES.items():
        rings = []
        for angle in PRIMARY:
            use = aperture(radius, cosine, angle, sign)
            flux = cube[:,use][keep]
            selected = mask[:,use][keep] if mask is not None else None
            data = dict(radius_arcsec=angle)
            selections = {'window': np.ones_like(flux, dtype=bool)}
            if selected is not None:
                selections['masked'] = selected
            for key, selection in selections.items():
                data[key] = stacked_speed(velocity[keep]-SYSTEMIC_KMS, width[keep], flux,
                                          np.sin(inc)*cosine[use], selection)
            rings.append(data)
        result[side] = dict(rings=rings)
        for key in selections:
            v = [row[key]['speed_kms'] for row in rings]
            result[side][key+'_dex'] = (None if None in v else
                contrast(np.asarray(PRIMARY), np.square(v)/np.asarray(PRIMARY)))
    return result


STAGES = ('force_dex', 'response_dex', 'streaming_dex', 'aperture_dex',
          'projected_dex', 'noiseless_dex', 'window_dex', 'masked_dex')
SHIFTS = ('response_shift_dex', 'pressure_shift_dex', 'aperture_shift_dex',
          'radial_shift_dex', 'instrument_window_shift_dex', 'noise_shift_dex', 'mask_shift_dex')


def evaluate(root):
    from ddo52_field_recovery import COMMON, MODELS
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
            for key in STAGES[:-2]:
                reports[model][side][key] = truth[key][side]
    return dict(common=common, models=reports,
                qumond_minus_nfw=compare(reports,'nfw_plus_baryons'),
                qumond_minus_local=compare(reports,'local_vector'))


def difference(a, b):
    return None if a is None or b is None else a-b


def compare(reports, control):
    gaps = {}
    for side in SIDES:
        gaps[side] = {k: difference(reports['qumond'][side][k], reports[control][side][k])
                      for k in STAGES}
    gaps['positive_minus_negative'] = {
        k: difference(gaps['positive_major_axis'][k], gaps['negative_major_axis'][k])
        for k in STAGES}
    for row in gaps.values():
        for key, before, after in zip(SHIFTS, STAGES[:-1], STAGES[1:], strict=True):
            row[key] = difference(row[after], row[before])
        row['net_shift_dex'] = difference(row['masked_dex'], row['force_dex'])
        if all(row[k] is not None for k in SHIFTS):
            np.testing.assert_allclose(sum(row[k] for k in SHIFTS), row['net_shift_dex'],
                                       atol=1e-12, rtol=0)
    return gaps


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    args = parser.parse_args()
    print(json.dumps(evaluate(args.root), indent=2, allow_nan=False))
