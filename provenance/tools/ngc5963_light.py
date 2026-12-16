"""Audit NGC 5963 S4G light and aperture coverage before the RAR test."""

import csv
import json
from pathlib import Path
import sys

from astropy.coordinates import SkyCoord
import numpy as np

from ddo133_light import growth, sky_difference, write_csv
from eso444_mhongoose_hi import read_image
from ngc1744_stellar_photometry import aperture_flux, ellipse_radius, fits_linear_wcs


def run(data):
    with (data / "NGC5963.s4gcat.csv").open() as stream:
        catalogue, = csv.DictReader(stream)
    if catalogue["object"] != "NGC5963":
        raise ValueError("Expected the NGC 5963 S4G catalogue entry")
    image, header = read_image(data / "NGC5963.phot.1.fits")
    mask, mask_header = read_image(data / "NGC5963.1.final_mask.fits")
    keys = "CTYPE1 CTYPE2 CRVAL1 CRVAL2 CRPIX1 CRPIX2 CD1_1 CD1_2 CD2_1 CD2_2".split()
    if (image.shape != mask.shape or header["BUNIT"].strip() != "MJy/sr"
            or any(header[key] != mask_header[key] for key in keys)):
        raise ValueError("Unregistered or uncalibrated S4G image")
    wcs = fits_linear_wcs(header)
    profile = np.genfromtxt(data / "NGC5963.1fx2a_noclean_fin.dat", usecols=(5, 7, 9, 11, 46, 47, 50),
                            missing_values="INDEF", filling_values=np.nan)
    profile = profile[(profile[:, -1] > 0) & np.isfinite(profile).all(axis=1)]
    if not np.all(np.diff(profile[:, -1]) > 0):
        raise ValueError("S4G P3 radii must increase")
    ellipticity, angle, x, y = profile[0, :4]
    np.testing.assert_allclose(profile[:, :4], np.broadcast_to(profile[0, :4], profile[:, :4].shape))
    centre = (x - 1, y - 1)
    position = wcs.pixel_to_world(*centre)
    listed = SkyCoord(float(catalogue["ra"]), float(catalogue["dec"]), unit="deg")
    offset = position.separation(listed).arcsec
    if offset > .2:
        raise ValueError(f"P3 and catalogue positions differ by {offset} arcsec")
    awes = SkyCoord("15h33m28.2s", "+56d33m36s")
    area = abs(np.linalg.det(wcs.pixel_scale_matrix))
    axis_ratio = 1 - ellipticity
    radii = ellipse_radius(image.shape, centre, axis_ratio, np.deg2rad(angle), np.sqrt(area) * 3600)
    edge = min(a.min() for a in (radii[0], radii[-1], radii[:, 0], radii[:, -1]))
    factor = 1e9 * area * np.deg2rad(1)**2
    sky, noise = float(catalogue["sky1"]), float(catalogue["esky1"])
    requests = (30., 60., 90., 120., 150., 180.)
    rows = []
    excluded = []
    for aperture in requests:
        if not profile[0, -1] <= aperture <= profile[-1, -1] or aperture >= edge:
            excluded.append(aperture)
            continue
        measured = aperture_flux(radii, image, mask, aperture, factor, sky)
        raw, corrected = growth({"profile": profile}, aperture)
        rows.append(dict(radius=aperture, **measured, p3_raw_mJy=raw, p3_corrected_mJy=corrected))
    if len(rows) < 2:
        raise ValueError("Insufficient P3 or mosaic coverage")
    annuli = [sky_difference(a, b, noise) for a, b in zip(rows[:-1], rows[1:], strict=True)]
    geometry = dict(
        image_shape=image.shape, pixel_arcsec=np.sqrt(area)*3600,
        p3_catalogue_offset_arcsec=offset, awes_p3_offset_arcsec=position.separation(awes).arcsec,
        p3_icrs_deg=(position.ra.deg, position.dec.deg), p3_axis_ratio=axis_ratio,
        p3_angle_from_image_y_deg=angle, image_edge_semimajor_arcsec=edge,
        p3_max_semimajor_arcsec=profile[-1, -1], excluded_apertures_arcsec=excluded,
        sky_MJy_sr=sky, large_scale_sky_MJy_sr=noise,
    )
    write_csv(Path("apertures.csv"), rows)
    write_csv(Path("annuli.csv"), annuli)
    Path("geometry.json").write_text(json.dumps(geometry, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
