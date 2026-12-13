"""Compare masked NGC 1744 IRAC1 aperture photometry with the S4G P3 growth curve."""

import argparse
import csv
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
import numpy as np

from eso444_mhongoose_hi import read_image


APERTURES_ARCSEC = (69.2, 130.9, 199.5, 216.0)


def ellipse_radius(shape, centre, q, angle, pixel_arcsec):
    """P3 angles turn counter-clockwise from image +y towards -x."""
    y, x = np.ogrid[:shape[0], :shape[1]]
    x, y = x - centre[0], y - centre[1]
    major = -x * np.sin(angle) + y * np.cos(angle)
    minor = x * np.cos(angle) + y * np.sin(angle)
    return pixel_arcsec * np.hypot(major, minor / q)


def aperture_flux(radius, image, mask, outer_arcsec, pixel_mjy_per_mjy_sr, sky):
    """Restore masked area with the mean of the unmasked pixels in each thin annulus."""
    aperture = radius < outer_arcsec
    valid = aperture & (mask == 0) & np.isfinite(image) & (image != 0)
    edges = np.r_[np.arange(0.0, outer_arcsec, 2.0), outer_arcsec]
    all_counts = np.histogram(radius[aperture], bins=edges)[0]
    counts = np.histogram(radius[valid], bins=edges)[0]
    if np.any((counts == 0) & (all_counts > 0)):
        raise ValueError(f"No usable pixels in at least one shell within {outer_arcsec} arcsec")
    signed_sum = np.histogram(radius[valid], bins=edges, weights=image[valid].astype(float) - sky)[0]
    mean = np.divide(signed_sum, counts, out=np.zeros_like(signed_sum), where=counts > 0)
    return {
        "direct_unmasked_mJy": float(signed_sum.sum() * pixel_mjy_per_mjy_sr),
        "area_restored_mJy": float(np.dot(mean, all_counts) * pixel_mjy_per_mjy_sr),
        "sky_response_mJy_per_MJy_sr": float(all_counts.sum() * pixel_mjy_per_mjy_sr),
        "masked_or_missing_fraction": float(1 - counts.sum() / all_counts.sum()),
    }


def measure(data):
    image, header = read_image(data / "NGC1744.phot.1.fits")
    mask, mask_header = read_image(data / "NGC1744.1.final_mask.fits")
    if image.shape != mask.shape or header["BUNIT"].strip() != "MJy/sr":
        raise ValueError("Unexpected NGC 1744 IRAC1 image or mask")
    sky_grid = ("CTYPE1", "CTYPE2", "CRVAL1", "CRVAL2", "CRPIX1", "CRPIX2", "CD1_1", "CD1_2", "CD2_1", "CD2_2")
    if any(header[k] != mask_header[k] for k in sky_grid):
        raise ValueError("The P1 and P2 sky grids differ")
    with (data / "NGC1744.s4gcat.csv").open(newline="") as stream:
        catalogue, = csv.DictReader(stream)
    if catalogue["object"] != "NGC1744":
        raise ValueError("Unexpected S4G object")
    sky, sky_error = float(catalogue["sky1"]), float(catalogue["esky1"])

    # P3 columns 6, 8, 10, 12, 47, 48, 51 are one-based in the published definitions.
    columns = np.genfromtxt(data / "NGC1744.1fx2a_noclean_fin.dat", usecols=(5, 7, 9, 11, 46, 47, 50),
                            missing_values="INDEF", filling_values=np.nan)
    columns = columns[(columns[:, -1] > 0) & np.isfinite(columns).all(axis=1)]
    ellip, angle, x, y, raw_mag, corrected_mag, radii = columns.T
    np.testing.assert_allclose(columns[:, :4], np.broadcast_to(columns[0, :4], columns[:, :4].shape))
    if not np.all(np.diff(radii) > 0) or radii[-1] < max(APERTURES_ARCSEC):
        raise ValueError("P3 growth curve does not cover the requested apertures")
    centre = (float(x[0] - 1), float(y[0] - 1))  # IRAF uses one-based pixels.
    # The aperture is defined in the P1 image. Use its linear sky transform for the centre cross-check.
    linear = fits_linear_wcs(header)
    measured = SkyCoord(*linear.wcs_pix2world(*centre, 0), unit="deg")
    reference = SkyCoord(float(catalogue["ra"]), float(catalogue["dec"]), unit="deg")
    if measured.separation(reference).arcsec > 0.1:
        raise ValueError("P3 centre does not match the catalogue position")
    pixel_area_deg2 = abs(np.linalg.det(linear.pixel_scale_matrix))
    pixel_arcsec = np.sqrt(pixel_area_deg2) * 3600
    q = 1 - ellip[0]
    radius = ellipse_radius(image.shape, centre, q, np.deg2rad(angle[0]), pixel_arcsec)
    conversion = 1e9 * pixel_area_deg2 * np.deg2rad(1)**2
    raw_flux, corrected_flux = [3631e3 * 10**(-0.4 * magnitude) for magnitude in (raw_mag, corrected_mag)]
    rows = []
    for aperture in APERTURES_ARCSEC:
        if min(radius[0].min(), radius[-1].min(), radius[:, 0].min(), radius[:, -1].min()) <= aperture:
            raise ValueError(f"Aperture exceeds the original mosaic at {aperture} arcsec")
        row = aperture_flux(radius, image, mask, aperture, conversion, sky)
        p3_raw, p3_corrected = (float(np.interp(aperture, radii, f)) for f in (raw_flux, corrected_flux))
        rows.append({
            "aperture_semimajor_arcsec": aperture,
            **row,
            "p3_uncorrected_mJy": p3_raw,
            "p3_corrected_mJy": p3_corrected,
            "relative_residual_to_p3_uncorrected": row["area_restored_mJy"] / p3_raw - 1,
            "absolute_large_scale_sky_term_mJy": row["sky_response_mJy_per_MJy_sr"] * sky_error,
        })
    return rows, {"p3_center_icrs_deg": [measured.ra.deg, measured.dec.deg],
                  "p3_axis_ratio": float(q), "p3_pa_image_deg": float(angle[0]),
                  "sky_MJy_sr": sky, "large_scale_sky_rms_MJy_sr": sky_error}


def fits_linear_wcs(header):
    header = header.copy()
    for key in list(header):
        if key.startswith(("A_", "B_", "AP_", "BP_")):
            del header[key]
    return WCS(header).celestial


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows, summary = measure(args.data)
    args.output.mkdir()
    with (args.output / "apertures.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (args.output / "geometry.json").open("x") as stream:
        json.dump(summary, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
