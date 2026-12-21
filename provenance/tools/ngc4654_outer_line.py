"""Measure continuum-subtracted narrowband brightness at the two outer major-axis sites."""
import sys
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales

from rar_wallaby_dr2_screen import read
from virgo_muse_footprints import inward_normals
from vertico_viva37 import write


def aperture(image, wcs, coord, pixels):
    x, y = wcs.world_to_pixel(coord)
    ix, iy = round(float(x)), round(float(y))
    half = int(np.ceil(pixels)) + 1
    if min(ix, iy) < half or ix + half >= image.shape[1] or iy + half >= image.shape[0]:
        return np.nan
    offsets = np.arange(-half, half + 1)
    selected = ((offsets + ix - x)**2 + (offsets[:, None] + iy - y)**2 <= pixels**2)
    values = image[iy-half:iy+half+1, ix-half:ix+half+1][selected]
    return np.mean(values, dtype=float) if np.all(np.isfinite(values)) else np.nan


def measure(image_file, stars):
    image, header = fits.getdata(image_file, header=True)
    wcs = WCS(header).celestial
    scales = proj_plane_pixel_scales(wcs) * 3600
    if not np.isclose(scales[0], scales[1], rtol=.005):
        raise ValueError("Expected square angular pixels")
    inputs = Path("provenance/results")
    gal = next(r for r in read(stars) if r["object"] == "NGC4654")
    centre = SkyCoord(float(gal["ra"]), float(gal["dec"]), unit="deg")
    line = next(s for s in (inputs/"vertico_viva37_inputs/geometry.tsv").read_text().splitlines() if s.startswith("NGC4654\t"))
    pa = (float(line.split("\t")[4]) - 5) % 180
    sites = centre.directional_offset_by(np.array([pa, pa+180])*u.deg, 104*u.arcsec)
    polygons = [inward_normals(r) for r in read(inputs/"virgo_muse_inputs/NGC4654_muse.csv")]
    rows = []
    blank = [centre.directional_offset_by(angle*u.deg, radius*u.arcsec)
             for radius in (245, 280, 315) for angle in np.arange(0,360,5)]
    for radius in (2., 4.):
        sample = np.array([aperture(image, wcs, c, radius/scales.mean()) for c in blank])
        finite = sample[np.isfinite(sample)]
        if len(finite) < 100:
            raise ValueError("Insufficient off-disc comparison apertures")
        median = np.median(finite)
        sigma = 1.4826 * np.median(abs(finite - median))
        if not sigma > 0:
            raise ValueError("Invalid off-disc scatter")
        for angle, site in zip((pa, pa+180), sites, strict=True):
            brightness = aperture(image, wcs, site, radius/scales.mean())
            if not np.isfinite(brightness):
                raise ValueError("Missing image data at the target")
            hits = sum(np.all(n @ site.cartesian.xyz.value >= -1e-12) for n in polygons)
            rows.append(dict(pa_deg=angle, ra_deg=site.ra.deg, dec_deg=site.dec.deg,
                             muse_products=int(hits), aperture_radius_arcsec=radius, finite_controls=len(finite),
                             pixel_scale_arcsec=scales.mean(), unit=header.get("BUNIT","unspecified"),
                             mean_native=brightness, control_median=median, control_scatter=sigma,
                             excess_over_scatter=(brightness-median)/sigma,
                             controls_at_least_as_bright=int((finite >= brightness).sum())))
    if {r["muse_products"] == 0 for r in rows} != {True, False}:
        raise ValueError("Site classification differs from original MUSE result")
    write("outer_sites.csv",rows)


if __name__ == "__main__":
    measure(Path(sys.argv[1]), Path(sys.argv[2]))
