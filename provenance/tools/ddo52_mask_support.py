"""Measure spectral mask coverage around a fixed published DDO 52 rotation model."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from ddo52_hi_refit import RADII, SYSTEMIC_KMS, PUBLISHED_ANGLES


def ring_support(offset, mask, flux, sigma, width):
    """Signed intensities use the same sightlines before and after masking."""
    if mask.shape != offset.shape or flux.shape != offset.shape or offset.shape[1] == 0:
        raise ValueError("Missing or inconsistent spectra")
    if not np.isfinite(flux).all() or not np.all((mask == 0) | (mask == 1)):
        raise ValueError("Need finite spectra and binary mask")
    if not np.isfinite(offset).all() or not np.isfinite(sigma) or sigma <= 0:
        raise ValueError("Invalid spectral coordinates")
    x = offset / sigma
    for name, keep in (("core", abs(x) <= 1), ("blue", (x >= -2) & (x < -1)),
                       ("red", (x > 1) & (x <= 2))):
        accepted = keep & (mask == 1)
        if not np.all(keep.any(axis=0)):
            raise ValueError("Truncated velocity window")
        intensity = flux * width[:, None]
        yield dict(window=name, sightlines=x.shape[1], channels_per_pixel=keep.sum(axis=0).mean(),
                   fraction_voxels_selected=accepted.sum()/keep.sum(),
                   fraction_sightlines_empty=(~accepted.any(axis=0)).mean(),
                   mean_all_jy_beam_kms=intensity[keep].sum()/x.shape[1],
                   mean_kept_jy_beam_kms=intensity[accepted].sum()/x.shape[1])


def spectral_grid(out, meta):
    """Yield the grid while both FITS arrays are open."""
    with fits.open(out/'natural_crop.fits') as source, fits.open(out/'fit/mask.fits') as masked:
        h = source[0].header
        cube, mask = source[0].data, masked[0].data
        if cube.shape != mask.shape or list(cube.shape) != meta['shape']:
            raise ValueError("Incorrect cube or mask dimensions")
        for i in '123':
            for key in ('CTYPE', 'CUNIT'):
                if h[key+i] != masked[0].header[key+i]:
                    raise ValueError("Mask axis mismatch")
            for key in ('CRPIX', 'CRVAL', 'CDELT'):
                np.testing.assert_allclose(h[key+i], masked[0].header[key+i], rtol=1e-9, atol=1e-10)
        w = WCS(h)
        velocity = np.asarray(meta['channel_velocity_km_s'])
        edges = w.spectral.pixel_to_world(np.arange(len(velocity)+1)-0.5).to_value('km/s')
        width = abs(np.diff(edges))
        y, x = np.indices(cube.shape[1:])
        cx, cy = meta['centre_zero_based']
        east, north = (w.celestial.pixel_scale_matrix @
                       np.stack([(x-cx).ravel(), (y-cy).ravel()]) * 3600).reshape(2,*x.shape)
        inc, pa = np.deg2rad(PUBLISHED_ANGLES)
        major = east*np.sin(pa) + north*np.cos(pa)
        minor = (east*np.cos(pa) - north*np.sin(pa))/np.cos(inc)
        radius = np.hypot(major, minor)
        cosine = np.divide(major, radius, out=np.zeros_like(radius), where=radius>0)
        np.testing.assert_allclose(velocity, w.spectral.pixel_to_world(
            np.arange(len(velocity))).to_value('km/s'), rtol=0, atol=1e-6)
        yield radius, cosine, inc, velocity, width, mask, cube


def measure(out):
    meta = json.loads((out/'cube_input.json').read_text())
    with (out/'comparison.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    np.testing.assert_array_equal([float(r['radius_arcsec']) for r in rows], RADII)
    for radius, cosine, inc, velocity, width, mask, cube in spectral_grid(out, meta):
        for angle, row in zip(RADII, rows):
            for sign in (-1, 1):
                use = (radius >= angle-4.5) & (radius < angle+4.5) & (sign*cosine >= np.cos(np.pi/6))
                centre = SYSTEMIC_KMS + float(row['vrot_published_km_s'])*np.sin(inc)*cosine[use]
                for entry in ring_support(velocity[:,None]-centre, mask[:,use], cube[:,use],
                                          float(row['dispersion_published_km_s']), width):
                    yield dict(radius_arcsec=angle, major_axis_sign=sign, **entry)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('products', type=Path)
    parser.add_argument('--baseline', type=Path)
    args = parser.parse_args()
    if args.baseline:
        # Check the voxel data directly because FITS creation dates change.
        for name in ('natural_crop.fits', 'fit/mask.fits'):
            with fits.open(args.baseline/name) as old, fits.open(args.products/name) as new:
                np.testing.assert_array_equal(old[0].data, new[0].data, err_msg=name)
    results = list(measure(args.products))
    with (args.products/'mask_support.csv').open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)
