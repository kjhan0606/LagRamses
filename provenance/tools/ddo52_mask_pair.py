"""Compare two SMOOTH thresholds on one injected DDO 52 cube."""
import argparse
import csv
import hashlib
from zipfile import ZipFile
import json
from pathlib import Path

import numpy as np
from astropy.io import fits

from ddo52_hi_refit import (CUBE_FILENAME, PARAM_FILENAME, PRIMARY, RADII,
                            contrast_weights, speed_contrast)


def alternative(base, other):
    lines = (base / PARAM_FILENAME).read_text().splitlines()
    for key in ('MASK SMOOTH', 'BLANKCUT 2.5', 'TWOSTAGE false', 'FACTOR 2',
                f'FITSFILE {base.resolve()/CUBE_FILENAME}', f'OUTFOLDER {base.resolve()/"fit"}'):
        if lines.count(key) != 1:
            raise ValueError(f'Unexpected parameter file, missing or repeated {key}')
    other.mkdir()
    for name in (CUBE_FILENAME, 'cube_input.json'):
        (other / name).symlink_to((base / name).resolve())
    lines[lines.index('BLANKCUT 2.5')] = 'BLANKCUT 2.0'
    lines[lines.index(f'OUTFOLDER {base.resolve()/"fit"}')] = f'OUTFOLDER {other.resolve()/"fit"}'
    (other / PARAM_FILENAME).write_text('\n'.join(lines)+'\n')


def score(rows, truth):
    np.testing.assert_array_equal([float(r['radius_arcsec']) for r in rows], RADII)
    good = np.array([r['usable_refit'] == 'True' for r in rows])
    primary = np.isin(RADII, PRIMARY)
    _, (weights,) = contrast_weights(np.log10(PRIMARY), 1)
    result = dict(missing_arcsec=RADII[~good].tolist(), complete=bool(good.all()))
    for name, key in [('rotation', 'vrot'), ('dispersion', 'dispersion')]:
        injected = np.asarray(truth[name+'_kms'])
        np.testing.assert_array_equal(injected, [float(r[key+'_published_km_s']) for r in rows])
        recovered = np.array([float(r[key+'_refit_km_s']) if use else np.nan
                              for r, use in zip(rows, good)])
        if not np.all(np.isfinite(recovered[good]) & (recovered[good] > 0)):
            raise ValueError('Invalid recovered speed')
        result[name+'_errors_kms'] = [float(x) if ok else None
                                     for x, ok in zip(recovered-injected, good)]
        if name == 'rotation':
            result['injected_dex'] = speed_contrast(injected[primary], weights)
            result['recovered_dex'] = (speed_contrast(recovered[primary], weights)
                                       if good[primary].all() else None)
    result['error_dex'] = (None if result['recovered_dex'] is None else
                           result['recovered_dex']-result['injected_dex'])
    return result


def signal_moments(offset, width, signal, cube, mask, sigma):
    """Line moments in the two-sigma window, stacking relative to the local projected centre."""
    if (offset.ndim != 2 or not offset.size or any(x.shape != offset.shape for x in (signal,cube,mask))
            or width.shape != (len(offset),) or not np.all((mask==0)|(mask==1))
            or not all(np.isfinite(x).all() for x in (offset,width,signal,cube,sigma))
            or min(width)<=0 or sigma<=0):
        raise ValueError("Invalid calibration spectrum")
    core = abs(offset)<=sigma
    blue = (offset>=-2*sigma)&(offset < -sigma)
    red = (offset>sigma)&(offset<=2*sigma)
    window = core|blue|red
    intensity = signal*width[:,None]
    noise = (cube.astype(float)-signal)*width[:,None]
    def moments(use):
        total = intensity[use].sum()
        if total<=0:
            return None
        v = offset[use]
        mean = intensity[use]@v/total
        var = intensity[use]@((v-mean)**2)/total
        return dict(centroid_kms=float(mean),width_kms=float(np.sqrt(var)))
    result = {}
    for key,region in (("blue",blue),("core",core),("red",red),("combined",window)):
        selected = region & (mask==1)
        total = intensity[region].sum()
        if total<=0 or not region.any(axis=0).all():
            raise ValueError("Incomplete injected line window")
        result[key] = dict(signal_fraction=float(intensity[selected].sum()/total),
                           mean_lost_signal_jy_beam_kms=float(intensity[region & (mask==0)].sum()/offset.shape[1]),
                           mean_selected_noise_jy_beam_kms=float(noise[selected].sum()/offset.shape[1]))
    full, kept = moments(window), moments(window & (mask==1))
    result.update(full=full,kept=kept,shift=None if kept is None else {k:kept[k]-full[k] for k in full})
    return result


def mask_response(base, other, archive):
    from astropy.wcs import WCS
    from ddo52_hi_calibration import emission, MEMBER, SYSTEMIC_KMS
    from ddo52_mask_support import spectral_grid

    meta = json.loads((base/"cube_input.json").read_text())
    truth = meta["calibration"]
    with ZipFile(archive) as z, z.open(MEMBER) as stream:
        table = np.loadtxt(stream)
    with fits.open(base/CUBE_FILENAME) as hdus:
        matrix = WCS(hdus[0].header).celestial.pixel_scale_matrix*3600
    signal = None
    rows = []
    for label,path in (("standard",base),("relaxed",other)):
        for radius,cosine,inc,velocity,width,mask,cube in spectral_grid(path,meta):
            if signal is None:
                signal,_ = emission(table,meta["shape"][1:],meta["centre_zero_based"],matrix,
                                    meta["beam_arcsec"],meta["beam_pa_deg"],velocity,width,truth["outer_scale_arcsec"])
                if hashlib.sha256(signal.tobytes()).hexdigest()!=truth["signal_sha256"]:
                    raise ValueError("Noiseless signal differs from injection")
            for angle,vrot,sigma in zip(RADII,truth["rotation_kms"],truth["dispersion_kms"],strict=True):
                for sign in (-1,1):
                    use = (radius>=angle-4.5)&(radius<angle+4.5)&(sign*cosine>=np.cos(np.pi/6))
                    centre = SYSTEMIC_KMS + vrot*np.sin(inc)*cosine[use]
                    values = signal_moments(velocity[:,None]-centre,width,signal[:,use],cube[:,use],mask[:,use],sigma)
                    rows.append(dict(mask=label,radius_arcsec=float(angle),major_axis_sign=sign,**values))
    return rows


def compare(base, other):
    for filename in (CUBE_FILENAME, 'cube_input.json'):
        if not (base / filename).samefile(other / filename):
            raise ValueError('Both fits must use the identical injected data')
    truth = json.loads((base/'cube_input.json').read_text())['calibration']
    report = dict(seed=truth['seed'], radii_arcsec=RADII.tolist())
    for label, path in [('standard', base), ('relaxed', other)]:
        with (path/'comparison.csv').open() as handle:
            report[label] = score(list(csv.DictReader(handle)), truth)
    with fits.open(base/'fit/mask.fits') as a, fits.open(other/'fit/mask.fits') as b:
        x, y = a[0].data, b[0].data
        if x.shape != y.shape or np.any(x > y) or not np.any(x < y):
            raise ValueError('Relaxed mask must strictly expand the standard mask')
        report['added_voxels'] = int(np.count_nonzero(x < y))
    first, second = report['standard'], report['relaxed']
    complete = first['complete'] and second['complete']
    report['paired_delta_dex'] = second['recovered_dex']-first['recovered_dex'] if complete else None
    report['opposite_signs'] = first['recovered_dex']*second['recovered_dex'] < 0 if complete else None
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['prepare', 'compare'])
    parser.add_argument('base', type=Path)
    parser.add_argument('other', type=Path)
    parser.add_argument("--archive",type=Path)
    args = parser.parse_args()
    if args.action == 'prepare':
        alternative(args.base, args.other)
    else:
        report = compare(args.base,args.other)
        if args.archive:
            report["signal_response"] = mask_response(args.base,args.other,args.archive)
        print(json.dumps(report, indent=2, allow_nan=False))
