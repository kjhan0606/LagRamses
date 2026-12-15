"""Check DDO 133 stellar apertures, astrometry and a coherent sky perturbation."""
import csv
import json
from pathlib import Path
import sys

from astropy.coordinates import SkyCoord
import numpy as np

from ddo133_baryon_inputs import CENTER, DISTANCE_MPC, STELLAR_PROFILE, write_csv
from eso444_mhongoose_hi import read_image
from ngc1744_stellar_photometry import aperture_flux, ellipse_radius, fits_linear_wcs


def photometry(root):
    with (root / "catalog_sky.csv").open() as f:
        cat, = csv.DictReader(f)
    if cat["object"] != "UGC07698":
        raise ValueError("Wrong catalogue object")
    image, hdr = read_image(root / "UGC07698.phot.1.fits")
    mask, mh = read_image(root / "UGC07698.1.final_mask.fits")
    keys = "CTYPE1 CTYPE2 CRVAL1 CRVAL2 CRPIX1 CRPIX2 CD1_1 CD1_2 CD2_1 CD2_2".split()
    if (image.shape != mask.shape or hdr["BUNIT"].strip() != "MJy/sr"
            or any(hdr[k] != mh[k] for k in keys)):
        raise ValueError("Unregistered or uncalibrated image")
    wcs = fits_linear_wcs(hdr)
    profile = np.genfromtxt(root / STELLAR_PROFILE, usecols=(5, 7, 9, 11, 46, 47, 50),
                            missing_values="INDEF", filling_values=np.nan)
    profile = profile[profile[:, -1] > 0]
    if not np.isfinite(profile).all() or not np.all(np.diff(profile[:, -1]) > 0):
        raise ValueError("Incomplete P3 profile")
    np.testing.assert_allclose(profile[:, :4], np.broadcast_to(profile[0, :4], profile[:, :4].shape))
    ellip, pa, x, y = profile[0, :4]
    position = wcs.pixel_to_world(x-1, y-1)
    listed = SkyCoord(float(cat["ra"]), float(cat["dec"]), unit="deg")
    offset = position.separation(listed).arcsec
    if offset > .2:
        raise ValueError(f"Check P3 registration, offset {offset} arcsec")
    area = abs(np.linalg.det(wcs.pixel_scale_matrix))
    radii = ellipse_radius(image.shape, (x-1, y-1), 1-ellip, np.deg2rad(pa), 3600*np.sqrt(area))
    limit = min(a.min() for a in [radii[0], radii[-1], radii[:, 0], radii[:, -1]])
    if limit <= profile[-1, -1]:
        raise ValueError("The final P3 aperture exceeds the mosaic")
    return dict(row=cat, image=image, mask=mask, wcs=wcs, radii=radii, p3=position,
                profile=profile, factor=1e9*area*np.deg2rad(1.)**2, edge=limit)


def growth(p, aperture):
    tab = p["profile"]
    if not tab[0, -1] <= aperture <= tab[-1, -1]:
        raise ValueError("No extrapolation of P3 magnitudes")
    flux = [np.interp(aperture, tab[:, -1], 3631e3*10**(-.4*tab[:, k])) for k in (4, 5)]
    return flux


def sky_difference(inner, outer, noise):
    """Both apertures see a single sky shift. Work in units of uncorrected flux."""
    delta = outer["area_restored_mJy"] - inner["area_restored_mJy"]
    area = outer["sky_response_mJy_per_MJy_sr"] - inner["sky_response_mJy_per_MJy_sr"]
    if area <= 0 or noise <= 0:
        raise ValueError("Need ordered apertures and positive large scale noise")
    return dict(inner=inner["radius"], outer=outer["radius"], nominal_mJy=delta,
                sky_term_mJy=area*noise, high_sky_mJy=delta-area*noise, low_sky_mJy=delta+area*noise,
                zero_in_sky_units=delta/(area*noise),
                p3_raw_mJy=outer["p3_raw_mJy"]-inner["p3_raw_mJy"],
                p3_corrected_mJy=outer["p3_corrected_mJy"]-inner["p3_corrected_mJy"])


def run(root, out):
    p = photometry(root)
    cat, centre = p["row"], p["p3"]
    sky, noise = float(cat["sky1"]), float(cat["esky1"])
    east, north = centre.spherical_offsets_to(CENTER)
    radius = centre.separation(CENTER).arcsec
    info = dict(p3_icrs_deg=[centre.ra.deg, centre.dec.deg], iorio_icrs_deg=[CENTER.ra.deg, CENTER.dec.deg],
                p3_to_catalogue_arcsec=centre.separation(SkyCoord(float(cat["ra"]), float(cat["dec"]),
                                                                  unit="deg")).arcsec,
                p3_to_iorio_EN_arcsec=[east.arcsec, north.arcsec], p3_to_iorio_arcsec=radius,
                p3_to_iorio_kpc=radius*DISTANCE_MPC*1e3*np.deg2rad(1/3600),
                edge_radius_arcsec=p["edge"], sky_MJy_sr=sky, large_scale_noise_MJy_sr=noise,
                catalogue_mJy=3631e3*10**(-.4*float(cat["mag1"])))
    rows = []
    for a in (float(cat["sma1_25p5"]), 154., 170.5, 220., 300., p["profile"][-1, -1]):
        def measure(background):
            return aperture_flux(p["radii"], p["image"], p["mask"], a, p["factor"], background)
        raw, corrected = growth(p, a)
        result = measure(sky)
        term = result["sky_response_mJy_per_MJy_sr"]*noise
        high = measure(sky+noise)["area_restored_mJy"]
        np.testing.assert_allclose(high, result["area_restored_mJy"]-term, atol=1.e-7, rtol=1.e-8)
        rows.append(dict(radius=a, **result, sky_term_mJy=term, p3_raw_mJy=raw, p3_corrected_mJy=corrected,
                         offset_mJy=result["area_restored_mJy"]-raw))
    outer = [sky_difference(rows[2], r, noise) for r in rows[3:]]
    out.mkdir()
    write_csv(out / "photometry.csv", rows)
    write_csv(out / "outer.csv", outer)
    (out / "geometry.json").write_text(json.dumps(info, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
