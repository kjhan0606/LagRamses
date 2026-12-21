"""Measure projected H I widths using only published velocity-integrated maps."""
import csv
import hashlib
import math
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import label

def rows(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))

def beam(width_major, width_minor, angle):
    return math.hypot(width_major * math.cos(angle), width_minor * math.sin(angle))

def quantiles(position, weight):
    order = np.argsort(position)
    total = np.cumsum(weight[order], dtype=float)
    return np.interp(np.array([0.25, 0.5, 0.75]) * total[-1],
                     total - 0.5 * weight[order], position[order])

catalog = {r['object']: r for r in rows('catalog.csv')}
checksums = dict(line.split()[::-1] for line in Path('maps.sha256').read_text().splitlines())
maps = Path('/home/kjhan/BackUP/rar/data/halogas/dr1v2')
screen = rows('screen.csv')
assert len(screen) == 24
records = []
for row in screen:
    if not (float(row['q']) < 0.20 and float(row['prior_arcsec']) > 120 and int(row['neighbours']) == 1):
        continue
    name = row['name']
    source = catalog[row['s4g']]
    centre = SkyCoord(float(source['ra'])*u.deg, float(source['dec'])*u.deg)
    path = maps / (name + '-HR_coldens.fits')
    assert hashlib.sha256(path.read_bytes()).hexdigest() == checksums[path.name]
    img, hdr = fits.getdata(path, header=True)
    assert img.ndim == 2
    labels, _ = label(np.isfinite(img) & (img > 0))
    good = labels > 0
    weights = np.bincount(labels[good], weights=img[good])
    y, x = np.where(labels == np.argmax(weights))
    col = img[y, x]
    sky = WCS(hdr).celestial.pixel_to_world(x,y).transform_to(centre.skyoffset_frame())
    pa = math.radians(float(row['pa']))
    offset_major = sky.lon.arcsec * math.sin(pa) + sky.lat.arcsec * math.cos(pa)
    offset_minor = sky.lon.arcsec * math.cos(pa) - sky.lat.arcsec * math.sin(pa)
    angle = pa - math.radians(hdr['BPA'])
    fwhm = [3600*hdr[k] for k in ('BMAJ','BMIN')]
    along = beam(*fwhm, angle)
    across = beam(*fwhm, angle + math.pi/2)
    # Every strip uses the same width, one major-direction beam.
    for fraction in (0.35, 0.55, 0.75):
        for side in (-1, 1):
            radius = fraction * float(row['r95']) * side
            selected = abs(offset_major-radius) <= along/2
            if not np.any(selected):
                raise ValueError((name, radius))
            low, median, high = quantiles(offset_minor[selected], col[selected])
            records.append(dict(name=name, fraction=fraction, x_arcsec=radius,
                                along_fwhm=along, across_fwhm=across,
                                median_arcsec=median, iqr_arcsec=high-low,
                                gaussian_equivalent_fwhm_over_beam=(high-low)/across*2.354820045/1.348979501))
assert records
with open('widths.csv','x') as out:
    writer = csv.DictWriter(out, fieldnames=records[0])
    writer.writeheader()
    writer.writerows(records)
