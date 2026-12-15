"""Compare masked NGC 1744 IRAC1 aperture photometry with the S4G P3 growth curve."""

import argparse
import csv
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import map_coordinates

from eso444_mhongoose_hi import read_image
from ngc1744_light_maps import light_maps
from ngc1744_mosaic import verify as verify_mosaic
from ngc1744_disc import CENTRE, disc_offsets, stellar_origin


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


def sky_order(pair, sky_error):
    """Order half-turn asymmetries for every common sky shift in a closed interval."""
    a,b = pair
    means = np.array([row["mean_signed_MJy_sr"] for row in pair],float)
    residuals = np.array([row["mean_abs_difference_MJy_sr"] for row in pair],float)
    if (not np.isfinite([*means,*residuals,sky_error]).all() or sky_error<0
            or np.any(residuals<0) or a["centre"]==b["centre"]):
        raise ValueError("Invalid sky interval or centre diagnostics")
    result = dict(lower_asymmetry_over_sky_interval=None, equality_sky_shift_MJy_sr=None)
    if min(means)<=sky_error:
        result["sky_order_status"] = "nonpositive_flux"
        return result
    # A_i = residual_i / (2*(mean_i - shift)). The cross product is affine.
    c,d = residuals*means[::-1]
    slope = residuals[1]-residuals[0]
    half_range = abs(slope)*sky_error
    margin = c-d
    tolerance = 32*np.finfo(float).eps*(c+d+half_range)
    if abs(margin)>half_range+tolerance:
        result.update(sky_order_status="strict",
                      lower_asymmetry_over_sky_interval=(a if margin<0 else b)["centre"])
    elif abs(margin)<half_range-tolerance:
        result.update(sky_order_status="reversal",equality_sky_shift_MJy_sr=float(-margin/slope))
    else:
        result["sky_order_status"] = "tie_or_unresolved"
    return result


def centre_support(image, mask, centres, matrix, sky, sky_error, edges):
    """Compare half-turn symmetry on identical disc offsets for two centres."""
    if image.shape != mask.shape or len(centres) != 2:
        raise ValueError("Expected a registered mask and two centres")
    # Use the same HI geometry and radial bin edges for both stellar apertures.
    # The shortest singular axis bounds the pixel radius even on skew grids.
    pitch = np.linalg.svd(matrix,compute_uv=False)[-1]
    if not np.isfinite(pitch) or pitch<=0:
        raise ValueError("Singular sky transform")
    n = int(np.ceil(edges[-1]/pitch))
    y, x = np.mgrid[-n:n+1, -n:n+1]
    east, north = np.einsum("ij,j...->i...", matrix, [x,y])
    major, minor = disc_offsets(east, north)
    radius = np.hypot(major,minor)
    use = (radius < edges[-1]) & ((y > 0) | ((y == 0) & (x > 0)))
    radii = radius[use]
    offsets = np.stack([y[use],x[use]])
    valid = (mask == 0) & np.isfinite(image) & (image != 0)
    samples = {}
    common = np.ones(len(radii),dtype=bool)
    for name, (cx,cy) in centres.items():
        coords = np.array([cy,cx])[:,None,None] + offsets[:,None,:]*np.array([1,-1])[None,:,None]
        coverage = map_coordinates(valid.astype(float),coords,order=1,mode="constant",cval=0)
        common &= np.all(coverage > 1-1e-10,axis=0)
        samples[name] = map_coordinates(np.where(valid,image,0.).astype(float),coords,order=1)
    rows = []
    for lo,hi in zip(edges[:-1],edges[1:]):
        aperture = (radii >= lo) & (radii < hi)
        keep = common & aperture
        count = int(keep.sum())
        if not count:
            raise ValueError(f"No common point pairs in {lo} to {hi} arcsec")
        for name,values in samples.items():
            first,second = values[:,keep]-sky
            residual = float(np.abs(first-second).sum())
            total = float((first+second).sum())
            row = dict(centre=name,inner_arcsec=float(lo),outer_arcsec=float(hi),
                       common_pairs=count,common_fraction=count/int(aperture.sum()),
                       mean_signed_MJy_sr=total/(2*count),mean_abs_difference_MJy_sr=residual/count)
            for label,delta in [('nominal',0),('higher_sky',sky_error),('lower_sky',-sky_error)]:
                denom = total-2*count*delta
                row['asymmetry_'+label] = residual/denom if denom > 0 else None
            rows.append(row)
        comparison = sky_order(rows[-2:], sky_error)
        for row in rows[-2:]:
            row.update(comparison)
    return rows


def registration(header, hi, pixels, maps):
    """Compare the actual deposited coordinates with two sky transformations."""
    linear = fits_linear_wcs(header)
    if tuple(linear.wcs.ctype) != ("RA---TAN","DEC--TAN") or linear.wcs.radesys != "ICRS":
        raise ValueError("Expected the S4G ICRS tangent plane")
    xy = np.asarray(pixels)
    local = np.array([maps["major_arcsec"],maps["minor_arcsec"]])
    origin = np.asarray(maps["origin_in_hi_disc_arcsec"])
    if (local.ndim!=2 or local.shape[0]!=2 or not local.shape[1] or xy.shape!=local.shape
            or xy.dtype.kind not in "iu" or np.any(xy<0) or origin.shape!=(2,)):
        raise ValueError("Invalid stellar pixel registration")
    placed = local+origin[:,None]
    frame = hi.skyoffset_frame()
    def project(wcs):
        sky = SkyCoord(*wcs.all_pix2world(*xy,0),unit="deg",frame="icrs").transform_to(frame)
        return np.asarray(disc_offsets(sky.lon.arcsec,sky.lat.arcsec))
    def difference(a,b):
        delta = a-b
        length = np.linalg.norm(delta,axis=0)
        if not np.isfinite(length).all():
            raise ValueError("Invalid sky projection")
        peak = int(np.argmax(length))
        return dict(max_arcsec=float(length[peak]),rms_arcsec=float(np.sqrt(np.mean(length**2))),
                    peak_pixel_xy=xy[:,peak].astype(int).tolist(),
                    peak_major_minor_arcsec=delta[:,peak].tolist())
    tangent = project(linear)
    result = dict(pixels=xy.shape[1],linear_minus_tan=difference(placed,tangent))
    if "A_ORDER" in header or "B_ORDER" in header:
        alternative = header.copy()
        for key in ("CTYPE1","CTYPE2"):
            alternative[key] += "-SIP"
        distorted = WCS(alternative).celestial
        if distorted.sip is None:
            raise ValueError("Missing distortion model")
        result["sip_minus_tan"] = difference(project(distorted),tangent)
    return result


def measure(data, output):
    image, header = read_image(data / "NGC1744.phot.1.fits")
    mask, mask_header = read_image(data / "NGC1744.1.final_mask.fits")
    if image.shape != mask.shape or header["BUNIT"].strip() != "MJy/sr":
        raise ValueError("Unexpected NGC 1744 IRAC1 image or mask")
    history = verify_mosaic(header,mask_header)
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
    hi = SkyCoord(*CENTRE, frame="icrs")
    hi_pixel = tuple(float(a) for a in linear.wcs_world2pix(hi.ra.deg,hi.dec.deg,0))
    centres = {"P3":centre, "HI":hi_pixel}
    diagnostics = centre_support(image, mask, centres, linear.pixel_scale_matrix*3600,
                                 sky, sky_error, np.arange(0,209,16))
    checks = {}
    for name, origin in centres.items():
        validation = []
        maps, shells, pixels = light_maps(image, mask, origin, linear.pixel_scale_matrix*3600,
                                  sky, np.arange(0,209,4), return_pixels=True, validation=validation)
        with (output / f"{name}_withheld.csv").open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=validation[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(validation)
        maps["origin_in_hi_disc_arcsec"] = stellar_origin(origin, hi_pixel, linear.pixel_scale_matrix*3600)
        checks[name] = registration(header,hi,pixels,maps)
        np.savez_compressed(output / f"{name}_light.npz", **maps)
        with (output / f"{name}_shells.csv").open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=shells[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(shells)
    return rows, diagnostics, {"centres_zero_based_xy":centres,
                  "disc_registration_arcsec":checks,
                  "mosaic":history,
                  "centre_separation_arcsec":float(hi.separation(measured).arcsec),
                  "disc_inc_deg":62., "disc_pa_deg":162.,
                  "pixel_to_east_north_arcsec":(linear.pixel_scale_matrix*3600).tolist(),
                  "p3_center_icrs_deg": [measured.ra.deg, measured.dec.deg],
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
    args.output.mkdir()
    rows, diagnostics, summary = measure(args.data, args.output)
    with (args.output / "apertures.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (args.output / "centres.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=diagnostics[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(diagnostics)
    with (args.output / "geometry.json").open("x") as stream:
        json.dump(summary, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
