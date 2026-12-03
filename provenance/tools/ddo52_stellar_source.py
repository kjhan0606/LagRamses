"""Construct a DDO 52 stellar-light source from photometry and audit its normalization."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from ddo52_baryon_inputs import DISTANCE_MPC
from sparc_feature_power import sha256


# Dale et al. (2009) Table 1 and IRSA S4G catalog (UGC04426).
APERTURE = SkyCoord("08h28m28.4s", "+41d51m24s")
A, B, PA = 103.0, 72.5, np.deg2rad(10)
S4G_SKY, S4G_LARGE_SCALE_RMS = 0.061046, 0.001896
ARCSEC_RAD = np.deg2rad(1 / 3600)
KPC_PER_ARCSEC = DISTANCE_MPC * 1000 * ARCSEC_RAD
# Solar Vega absolute magnitude 3.24 at 3.6 microns, IRAC-1 Vega zero point in Jy.
LSUN_PER_MJY = (DISTANCE_MPC * 1e5)**2 / (1000 * 280.9 * 10**(-0.4 * 3.24))


def read_image(path):
    with fits.open(path) as hdul:
        hdul.verify("exception")
        h = hdul[0].header.copy()
        data = hdul[0].data.copy()
    if h["AORKEY"] != 22532352 or h["BUNIT"].strip() != "MJy/sr":
        raise ValueError(f"Unexpected exposure or units in {path}")
    # The mosaics declare TAN. The S4G header retains detector SIP keywords.
    # Matched point sources in the two mosaics support the rectified TAN grid.
    for key in list(h):
        if key.startswith(("A_", "B_", "AP_", "BP_")):
            del h[key]
    return data, WCS(h).celestial


def aperture_test(path, mask, mask_wcs, use_catalogue_sky):
    image, wcs = read_image(path)
    y, x = np.indices(image.shape)
    sky = wcs.pixel_to_world(x, y)
    off = sky.transform_to(APERTURE.skyoffset_frame())
    east, north = off.lon.arcsec, off.lat.arcsec
    radius = np.hypot(east*np.sin(PA) + north*np.cos(PA), (east*np.cos(PA) - north*np.sin(PA))*A/B)
    my, mx = mask_wcs.world_to_array_index(sky)
    inside = (mx >= 0) & (my >= 0) & (mx < mask.shape[1]) & (my < mask.shape[0])
    valid = np.isfinite(image)
    clean = valid & inside
    clean[inside] &= mask[my[inside], mx[inside]] == 0
    if not np.all(valid[radius < A] & inside[radius < A]):
        raise ValueError("Dale aperture extends outside the image or mask")
    correction = 0.910 + 0.82 * np.exp(-np.sqrt(A*B)**0.370)
    mjy_per_pixel = 1e9 * abs(np.linalg.det(wcs.pixel_scale_matrix)) * np.deg2rad(1)**2
    backgrounds = {}
    for inner, outer in ((130, 160), (160, 190), (190, 220)):
        sel = (radius >= inner) & (radius < outer) & clean
        backgrounds[f"{inner}-{outer} arcsec"] = float(np.median(image[sel]))
    if use_catalogue_sky:
        backgrounds["P3 catalogue"] = S4G_SKY
    bins = np.linspace(0, A, 22)
    aperture_rows = []
    for label, background in backgrounds.items():
        integrated = []
        for available in (valid, clean):
            total = 0.0
            for lo, hi in zip(bins, bins[1:]):
                ring = (radius >= lo) & (radius < hi)
                intensity = np.mean(image[ring & available], dtype=np.float64)
                total += ring.sum() * (intensity - background)
            integrated.append(float(total * mjy_per_pixel * correction))
        aperture_rows.append({"sky_region": label, "sky_MJy_sr": background,
                              "unmasked_mJy": integrated[0], "masked_mJy": integrated[1]})
    report = {"masked_or_missing_fraction": float(1 - np.mean(clean[radius < A])),
              "extended_aperture_factor": float(correction), "measurements": aperture_rows}
    if use_catalogue_sky:
        report["flux_change_mJy_for_one_large_scale_sky_rms"] = float(
            (radius < A).sum() * mjy_per_pixel * correction * S4G_LARGE_SCALE_RMS)
    return report


def radial_source(profile, rings):
    # P3 columns 6, 43, 48, 49, 51 (one-based).
    ellip, intens, mag, sky_error, radius = np.genfromtxt(
        profile, usecols=(5, 42, 47, 48, 50), missing_values="INDEF", filling_values=np.nan, unpack=True)
    valid = radius > 0
    r, intensity, noise = radius[valid], intens[valid], sky_error[valid]
    q = float(1 - np.median(ellip[valid]))
    np.testing.assert_allclose(1-ellip[valid], q)
    cumul = 3631e3 * 10**(-0.4 * mag[valid])
    if not np.all(np.isfinite(cumul)) or not np.all(np.diff(r) > 0):
        raise ValueError("Invalid S4G curve of growth")
    centers = np.array(rings)
    mid = (centers[:-1] + centers[1:]) / 2
    edges = np.r_[0, (3*centers[0]-centers[1])/2, mid, (3*centers[-1]-centers[-2])/2]
    if edges[-1] > r[-1] or centers[0] < r[0]:
        raise ValueError("S4G profile does not cover the requested rings")
    sb = np.interp(centers, r, intensity)
    sigma = np.interp(centers, r, noise)
    # Exponential scale length from the 3.6 micron outer fit in Herrmann et al. Table 4.
    h = 0.84 / KPC_PER_ARCSEC
    def continuation(threshold):
        first_low = np.flatnonzero(sb < threshold * sigma)
        if not len(first_low) or first_low[0] == 0:
            raise ValueError("Cannot locate measured inner profile and sky-sensitive outer disc")
        join = centers[first_low[0]-1]
        join_flux = np.interp(join, r, cumul)
        factor = 2*np.pi*q * ARCSEC_RAD**2 * 1e9 * np.interp(join, r, intensity) * h
        return join, join_flux, factor, join_flux + factor * (join + h)

    join, join_flux, tail_factor, total_flux = continuation(3)
    measured = np.interp(edges, np.r_[0, r], np.r_[0, cumul])
    adopted = measured.copy()
    outer = edges > join
    adopted[outer] = total_flux - tail_factor * (edges[outer]+h) * np.exp(-(edges[outer]-join)/h)
    if not np.all(np.diff(adopted) > 0):
        raise ValueError("Nonpositive stellar luminosity in a source annulus")
    rows = []
    for j, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        area_pc2 = np.pi*(hi**2 - lo**2)*(KPC_PER_ARCSEC*1000)**2
        light = (adopted[j+1]-adopted[j])*LSUN_PER_MJY
        rows.append({"inner_kpc": lo*KPC_PER_ARCSEC, "outer_kpc": hi*KPC_PER_ARCSEC,
                     "measured_shell_mJy": measured[j+1]-measured[j],
                     "source_shell_Lsun": light, "faceon_Lsun_pc2": light/area_pc2,
                     "sigma_star_Msun_pc2_ML05": 0.5*light/area_pc2})
    catalog_flux = 3631e3 * 10**(-0.4*15.487)
    fluxes = {"measured_inner_plus_outer_exponential": total_flux, "S4G_asymptotic": catalog_flux,
              "Dale_aperture": 4.3}
    report = {"projected_axis_ratio": q, "kpc_per_arcsec": KPC_PER_ARCSEC,
              "profile_semimajor_axis_max_arcsec": float(r[-1]), "join_arcsec": join,
              "join_kpc": join*KPC_PER_ARCSEC, "join_intensity_MJy_sr": float(np.interp(join, r, intensity)),
              "join_cumulative_mJy": join_flux, "outer_h_kpc": 0.84, "luminosity_Lsun_per_mJy": LSUN_PER_MJY,
              "model_luminosity_beyond_last_shell_Lsun": (total_flux-adopted[-1])*LSUN_PER_MJY,
              "flux_mJy": fluxes, "mass_Msun_ML05": {k: 0.5*v*LSUN_PER_MJY for k,v in fluxes.items()},
              "ring_centers_arcsec": centers.tolist(), "ring_intensity_MJy_sr": sb.tolist(),
              "ring_sky_term_MJy_sr": sigma.tolist()}
    report["outer_join_sensitivity"] = []
    for threshold in (2, 3, 4):
        rj, fj, _, total = continuation(threshold)
        report["outer_join_sensitivity"].append({"intensity_over_sky_term": threshold,
            "join_arcsec": rj, "total_flux_mJy": total, "tail_fraction": 1 - fj/total})
    return rows, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("map_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    s4g = args.map_dir / "s4g"
    p1 = s4g / "UGC04426.phot.1.fits"
    p2 = s4g / "UGC04426.1.final_mask.fits"
    p3 = s4g / "UGC04426.1fx2a_noclean_fin.dat"
    lt = args.map_dir / "ddo52_irac1.fits"
    with (Path(__file__).resolve().parents[1] / "results/rar_feature_sample_20261203/ddo52_rings.csv").open() as f:
        centers = [float(r["radius_arcsec"]) for r in csv.DictReader(f) if r["map"] == lt.name]
    mask, mask_wcs = read_image(p2)
    rows, report = radial_source(p3, centers)
    report["inputs_sha256"] = {path.name: sha256(path) for path in (p1, p2, p3, lt)}
    report["common_Dale_aperture"] = {p.name: aperture_test(p, mask, mask_wcs, p == p1) for p in (p1, lt)}
    with (args.output_dir / "stellar_annuli.csv").open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (args.output_dir / "summary.json").open("x") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
