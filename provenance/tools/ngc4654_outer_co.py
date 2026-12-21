"""Check CO coverage at the registered opposing outer positions in NGC 4654."""
import csv
import sys
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS


def measure(folder, sites):
    with sites.open() as stream:
        endpoints = {float(r["pa_deg"]): (float(r["ra_deg"]), float(r["dec_deg"])) for r in csv.DictReader(stream)}
    if set(endpoints) != {115., 295.}:
        raise ValueError("Unexpected reference endpoints")
    coords = SkyCoord(list(endpoints.values()), unit=u.deg)
    if not np.isclose(coords[0].separation(coords[1]).arcsec, 208., atol=.01, rtol=0):
        raise ValueError("Inconsistent outer radius")
    results = []
    for mask in ("broad", "strict"):
        prefix = f"ngc4654_12m+7m+tp_co21_{mask}_"
        flux, header = fits.getdata(folder/(prefix+"mom0.fits"), header=True)
        error, other = fits.getdata(folder/(prefix+"emom0.fits"), header=True)
        wcs = WCS(header).celestial
        if flux.ndim != 2 or flux.shape != error.shape or not wcs.wcs.compare(WCS(other).celestial.wcs):
            raise ValueError("Incompatible CO data grids")
        if header["BUNIT"] != other["BUNIT"] or header["BUNIT"].strip() != "K km s-1":
            raise ValueError("Unknown integrated intensity units")
        beam = float(header["BMAJ"])*3600
        if not np.isclose(beam, header["BMIN"]*3600, rtol=1.e-6) or beam <= 0:
            raise ValueError("Expected a circular beam")
        y, x = np.indices(flux.shape)
        pixels = wcs.pixel_to_world(x, y)
        valid = np.isfinite(flux) & np.isfinite(error) & (error > 0)
        snr = np.divide(flux, error, out=np.full(flux.shape, np.nan), where=valid)
        detected = valid & (snr >= 3)
        if not detected.any():
            raise ValueError("Empty detection map")
        for (pa, _), target in zip(endpoints.items(), coords, strict=True):
            distance = pixels.separation(target).arcsec
            iy, ix = wcs.world_to_array_index(target)
            inside = 0 <= iy < flux.shape[0] and 0 <= ix < flux.shape[1]
            local = distance <= beam/2
            results.append(dict(mask=mask, pa_deg=pa, beam_arcsec=beam, in_image=int(inside),
                                nearest_pixel_snr=snr[iy, ix] if inside and valid[iy, ix] else "",
                                half_fwhm_pixels=int(local.sum()), half_fwhm_valid=int((local & valid).sum()),
                                half_fwhm_detected=int((local & detected).sum()),
                                nearest_valid_arcsec=float(distance[valid].min()),
                                nearest_detection_arcsec=float(distance[detected].min())))
    with open("outer_co.csv", "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    measure(Path(sys.argv[1]), Path(sys.argv[2]))
