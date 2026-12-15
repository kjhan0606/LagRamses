"""Fixed SPARC development rings. Geometry only, with no kinematic inputs."""
import csv
import re
import sys
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_area

src, out = map(Path, sys.argv[1:])
out.mkdir()
pa = np.deg2rad(np.arange(180))[:, None, None]
phi = np.deg2rad(np.arange(360))
records = []
coverage = []
maps = [
    (4.25, 63, 6, [1.24, 2.06, 2.89],
     dict(sparc=(198.6166561, 45.9197619), little=(198.6133333, 45.9294444)),
     ['DDO168_NA_X0_P_R.FITS', 'DDO168_R_X0_P_R.FITS', 'UGC08320_irac1.fits']),
    (2.08, 42, 10, [2.72, 4.54, 6.36], dict(sparc=(13.7228292, -37.6843806)),
     ['ngc300_atca_mom0.fits.gz', 'NGC0300.phot.1.fits', 'NGC0300.1.final_mask.fits'])
]


def beam(h):
    if 'BMAJ' in h:
        return h['BMAJ'], h['BMIN'], h['BPA']
    hits = re.findall(r'CLEAN BMAJ=\s*(\S+) BMIN=\s*(\S+) BPA=\s*(\S+)', str(h['HISTORY']))
    return tuple(map(float, hits[-1]))


def footprints(image, w, coord, radii, ci):
    a = radii[:, None] * np.cos(phi)
    b = radii[:, None] * np.sin(phi) * ci
    east = a * np.sin(pa) + b * np.cos(pa)
    north = a * np.cos(pa) - b * np.sin(pa)
    pts = coord.directional_offset_by(np.arctan2(east, north)*u.rad,
                                     np.hypot(east, north)*u.arcsec)
    px, py = w.world_to_pixel(pts)
    residual = pts.separation(w.pixel_to_world(px, py)).arcsec.max()
    assert residual < 0.001, residual
    x, y = (np.rint(v).astype(int) for v in (px, py))
    inside = (x >= 0) & (y >= 0) & (x < image.shape[1]) & (y < image.shape[0])
    values = np.full(x.shape, np.nan)
    values[inside] = image[y[inside], x[inside]]
    return residual, dict(inside=inside, finite=np.isfinite(values), positive=values > 0,
                zero=values == 0)


for distance, nominal, err, rings, centres, names in maps:
    radii = np.rad2deg(np.array(rings)/(distance*1000))*3600
    gap = np.diff(radii).min()
    for name in names:
        im, h = fits.getdata(src/name, header=True, memmap=False)
        im = im.squeeze()
        assert im.ndim == 2
        # S4G mosaics declare TAN, with untagged detector coefficients.
        # Use the declared projection for a conditional footprint check.
        if name.startswith('NGC0300'):
            assert (h['CTYPE1'], h['CTYPE2']) == ('RA---TAN', 'DEC--TAN')
            for k in list(h):
                if re.fullmatch(r'(A|B|AP|BP)_(ORDER|[0-9]+_[0-9]+)', k):
                    del h[k]
        wcs = WCS(h).celestial
        assert wcs.sip is None
        area = abs(proj_plane_pixel_area(wcs))
        gas = name.startswith(('DDO', 'ngc'))
        if gas:
            assert h['BUNIT'].strip() == 'JY/B*M/S'
            maj, minor, angle = beam(h)
            flux = np.nansum(im, dtype=float)*area*4*np.log(2)/(1000*np.pi*maj*minor)
            assert 0 < minor <= maj and flux > 0
        for label, centre in centres.items():
            for inc in (nominal-err, nominal, nominal+err):
                ci = np.cos(np.deg2rad(inc))
                key = dict(file=name, centre=label, inc=inc)
                row = dict(**key, pixel_arcsec=3600*np.sqrt(area), gap_arcsec=gap)
                if gas:
                    low, high = 3600*max(maj, minor/ci), 3600*maj/ci
                    theta = pa.ravel()-np.deg2rad(angle)
                    rot = np.array([[np.cos(theta), -np.sin(theta)],
                                    [np.sin(theta)/ci, np.cos(theta)/ci]]).transpose(2, 0, 1)
                    width = np.linalg.svd(rot * [maj, minor], compute_uv=False)[:, 0]*3600
                    assert width.min() >= low-1e-6 and width.max() <= high+1e-6
                    row.update(major=maj*3600, minor=minor*3600, bpa=angle,
                               best=low, worst=high, passing_pa=int((width <= gap).sum()),
                               Jy_km_s=flux, HI_Msun=235600*distance**2*flux)
                row["max_roundtrip_arcsec"], fractions = footprints(im, wcs, SkyCoord(*centre, unit='deg'), radii, ci)
                for j, radius in enumerate(rings):
                    ring = dict(**key, kpc=radius, arcsec=radii[j])
                    for metric, mask in fractions.items():
                        f = mask[:, j].mean(axis=-1)
                        ring[metric+'_min'] = f.min()
                        ring[metric+'_max'] = f.max()
                    coverage.append(ring)
                records.append(row)

for filename, rows in [('summary', records), ('coverage', coverage)]:
    with (out/(filename+'.csv')).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
