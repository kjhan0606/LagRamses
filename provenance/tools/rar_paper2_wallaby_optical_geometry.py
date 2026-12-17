"""Measure preliminary disc geometry and grz profiles from native optical coadds."""
import argparse
from collections import defaultdict
import csv
import hashlib
import math
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares
from scipy.stats import binned_statistic_2d

PIXEL = 0.262
PIXEL_AREA = PIXEL**2
COARSE = 3.0
Q0 = 0.2
# NPRIMARY splices overlapping bricks. The remaining listed bits exclude
# bright/medium stars, saturation, ALLMASK, bailout, and globular clusters.
BAD = sum(1 << bit for bit in (0, 1, 2, 3, 4, 5, 6, 7, 10, 11, 13))


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    if not rows:
        Path(path).write_text("\n")
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with Path(path).open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def verified(path, receipt):
    if path.stat().st_size != int(receipt["bytes"]):
        raise ValueError(f"Product length mismatch: {path.name}")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024**2), b""):
            digest.update(block)
    if digest.hexdigest() != receipt["sha256"]:
        raise ValueError(f"Product hash mismatch: {path.name}")
    return path


def matching_wcs(cut_header, full_header, x0, y0, shape):
    a, b = WCS(cut_header).celestial, WCS(full_header).celestial
    x = np.array([0., shape[1] - 1., shape[1] / 2])
    y = np.array([0., shape[0] - 1., shape[0] / 2])
    ra, dec = a.pixel_to_world_values(x, y)
    ra_b, dec_b = b.pixel_to_world_values(x + x0, y + y0)
    delta_ra = (ra - ra_b + 180.) % 360. - 180.
    distance = np.hypot(delta_ra * np.cos(np.deg2rad(dec)), dec - dec_b) * 3600.
    if np.max(distance) > 0.02:
        raise ValueError("Native coadd and ancillary WCS differ")


def crop_asset(path, header, ext):
    x0, y0 = int(header["BRICK_X0"]), int(header["BRICK_Y0"])
    shape = (int(header["NAXIS2"]), int(header["NAXIS1"]))
    with fits.open(path, memmap=True) as hdus:
        hdu = hdus[ext]
        matching_wcs(header, hdu.header, x0, y0, shape)
        cropped = np.asarray(hdu.section[y0:y0 + shape[0], x0:x0 + shape[1]])
    if cropped.shape != shape:
        raise ValueError(f"Ancillary product does not cover native cutout: {path.name}")
    return cropped


def offsets(wcs, x, y, ra0, dec0):
    """Gnomonic offsets east and north relative to the chosen catalogue position."""
    ra, dec = wcs.pixel_to_world_values(x, y)
    dra = np.deg2rad((ra - ra0 + 180.) % 360. - 180.)
    d, d0 = np.deg2rad(dec), math.radians(dec0)
    denominator = np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(dra)
    scale = 180. / np.pi * 3600.
    east = scale * np.cos(d) * np.sin(dra) / denominator
    north = scale * (np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(dra)) / denominator
    return east.astype(np.float32), north.astype(np.float32)


def group_hdus(hdus):
    groups = defaultdict(dict)
    for hdu in hdus[1:]:
        h = hdu.header
        key = (h["BRICK"], h["BRICK_X0"], h["BRICK_Y0"], h["NAXIS1"], h["NAXIS2"])
        pair = (h["BAND"], h["IMAGETYP"])
        if pair in groups[key]:
            raise ValueError("Duplicate native image extension")
        groups[key][pair] = hdu
    return groups


def load_native(source, receipt, assets, native_dir, ancillary_dir):
    path = verified(native_dir / receipt["file"], receipt)
    all_east, all_north, all_flux, all_var = [], [], [], []
    psf_samples = defaultdict(list)
    primary_count = 0
    cached = {}
    def asset(brick, product):
        key = (brick, product)
        if key not in cached:
            record = assets.get(key)
            if record is None or record["status"] != "downloaded":
                raise ValueError(f"Missing {product} for brick {brick}")
            cached[key] = verified(ancillary_dir / record["file"], record)
        return cached[key]

    with fits.open(path, memmap=True) as hdus:
        groups = group_hdus(hdus)
        for key, group in groups.items():
            brick = key[0]
            if set(group) != {(band, kind) for band in "grz" for kind in ("image", "invvar")}:
                raise ValueError(f"Incomplete native grz group for {brick}")
            h = group["r", "image"].header
            wcs = WCS(h).celestial
            shape = group["r", "image"].shape
            mask = crop_asset(asset(brick, "maskbits"), h, "MASKBITS")
            valid = (mask & BAD) == 0
            primary_count += int(np.count_nonzero((mask & 1) == 0))
            flux, variance = [], []
            for band in "grz":
                img_hdu, ivar_hdu = group[band, "image"], group[band, "invvar"]
                for member in (img_hdu, ivar_hdu):
                    matching_wcs(h, member.header, 0, 0, shape)
                img = np.asarray(img_hdu.data, dtype=np.float32)
                ivar = np.asarray(ivar_hdu.data, dtype=np.float32)
                valid &= np.isfinite(img) & np.isfinite(ivar) & (ivar > 0)
                psf = crop_asset(asset(brick, f"psfsize-{band}"), h, 1)
                valid &= np.isfinite(psf) & (psf > 0)
                psf_samples[band].extend(psf[valid][::1000].astype(float))
                flux.append(img)
                variance.append(ivar)
            # Keep all valid native samples once using the primary-brick bit.
            y, x = np.where(valid)
            east, north = offsets(wcs, x, y, float(source["ra"]), float(source["dec"]))
            all_east.append(east)
            all_north.append(north)
            all_flux.append(np.stack([f[valid] for f in flux], axis=1))
            all_var.append(np.stack([1. / v[valid] for v in variance], axis=1))
    if not all_east or sum(len(a) for a in all_east) < 1000:
        raise ValueError("Too few valid common-band native pixels")
    return (np.concatenate(all_east), np.concatenate(all_north), np.concatenate(all_flux),
            np.concatenate(all_var), {b: float(np.median(psf_samples[b])) for b in "grz"}, primary_count)


def angle_difference(a, b):
    return abs((a - b + 90) % 180 - 90)


def inclination(q):
    return float(np.rad2deg(np.arccos(np.sqrt(max(0., (q*q - Q0*Q0) / (1 - Q0*Q0))))))


def ellipse_radius(x, y, east, north, q, pa):
    pa = np.deg2rad(pa)
    dx, dy = x - east, y - north
    major = dx * np.sin(pa) + dy * np.cos(pa)
    minor = dx * np.cos(pa) - dy * np.sin(pa)
    return np.hypot(major, minor / q)


def coarse_images(east, north, flux, radius):
    edge = np.arange(-math.ceil(radius / COARSE) * COARSE,
                     (math.ceil(radius / COARSE) + 1) * COARSE, COARSE)
    centre = (edge[1:] + edge[:-1]) / 2
    count, _, _, _ = binned_statistic_2d(east, north, flux[:, 0], statistic="count", bins=(edge, edge))
    grids = []
    for k in range(3):
        grid, _, _, _ = binned_statistic_2d(east, north, flux[:, k] / PIXEL_AREA,
                                         statistic="median", bins=(edge, edge))
        grid[count * PIXEL_AREA / COARSE**2 < 0.5] = np.nan
        grids.append(grid)
    x, y = np.meshgrid(centre, centre, indexing="ij")
    return x, y, grids


def seed_geometry(x, y, signal, radius, hint):
    valid = np.isfinite(signal) & (np.hypot(x, y) < radius)
    sky = np.median(signal[valid & (np.hypot(x, y) > 0.75 * radius)])
    image = np.where(valid, np.maximum(signal - sky, 0), 0)
    clipped = np.minimum(image, np.percentile(image[image > 0], 98))
    peak = gaussian_filter(clipped, sigma=1.0)
    peak[np.hypot(x, y) > min(45., radius * .7)] = -np.inf
    j = np.unravel_index(np.argmax(peak), peak.shape)
    east, north = x[j], y[j]
    if hint is not None:
        east, north = hint[:2]
    dx, dy = x - east, y - north
    keep = valid & (np.hypot(dx, dy) < min(radius * .7, 70.))
    weight = clipped[keep]
    if weight.sum() <= 0:
        raise ValueError("No extended optical signal in geometry seed aperture")
    xy = np.stack((dx[keep], dy[keep]), axis=1)
    cov = (xy.T * weight) @ xy / weight.sum()
    values, vectors = np.linalg.eigh(cov)
    q = np.clip(np.sqrt(max(values[0], .01) / max(values[1], .01)), .15, .95)
    pa = np.rad2deg(np.arctan2(*vectors[:, 1])) % 180
    if hint is not None and 0.1 < hint[2] <= 1:
        q, pa = np.clip(hint[2], .15, .95), hint[3] % 180
    scale = np.clip(np.sqrt(max(values[1], 1.)), 3., radius * .55)
    return east, north, q, pa, scale


def optical_fit(x, y, grid, radius, inner, seed, variant):
    east0, north0, q0, pa0, scale0 = seed
    distance = np.hypot(x - east0, y - north0)
    select = np.isfinite(grid) & (distance <= radius) & (distance >= inner)
    bg = np.isfinite(grid) & (distance > .75 * radius) & (distance <= radius)
    if np.count_nonzero(select) < 50 or np.count_nonzero(bg) < 20:
        raise ValueError(f"Insufficient optical cells for {variant}")
    sky = np.median(grid[bg])
    mad = 1.4826 * np.median(np.abs(grid[bg] - sky))
    peak = np.percentile(grid[select] - sky, 98)
    if not np.isfinite(peak) or peak <= 0:
        raise ValueError(f"No positive optical brightness for {variant}")
    noise = max(mad, peak * .003, 1e-8)
    xx, yy, data = x[select], y[select], grid[select]
    # Parameterization is an outer-disc geometry diagnostic with a flexible
    # Sérsic-like radial shape. The PSF core is excluded in all fitted variants.
    def residual(p):
        east, north, q, pa, logscale, logamp, power, background = p
        r = ellipse_radius(xx, yy, east, north, q, pa)
        model = np.exp(logamp - (r / np.exp(logscale))**power) + background
        return (model - data) / noise
    limits = 45.
    start = [np.clip(east0, -44.9, 44.9), np.clip(north0, -44.9, 44.9), q0, pa0,
             np.log(np.clip(scale0, 2.1, radius * .95)), np.log(peak), 1., sky]
    lower = [-limits, -limits, .1, pa0 - 180, np.log(2.), np.log(peak * .05), .35, sky - 5 * noise]
    upper = [limits, limits, .999, pa0 + 180, np.log(radius), np.log(peak * 300), 2.5, sky + 5 * noise]
    fit = least_squares(residual, start, bounds=(lower, upper), x_scale="jac", loss="soft_l1",
                        f_scale=1.5, max_nfev=130)
    east, north, q, pa, scale, amp, power, background = fit.x
    return dict(variant=variant, east_arcsec=east, north_arcsec=north, q=q, pa_deg=pa % 180,
                inclination_deg=inclination(q), scale_arcsec=np.exp(scale), amplitude=np.exp(amp), power=power,
                background_nmgy_arcsec2=background, coarse_noise=noise, fitted_cells=int(select.sum()),
                fit_success=int(fit.success), median_abs_residual_sigma=float(np.median(np.abs(fit.fun))),
                inner_cut_arcsec=inner, outer_cut_arcsec=radius)


def profiles(source, east, north, flux, variance, geometry, backgrounds):
    beam = float(source["beam_major_arcsec"])
    halfspan = .5 * float(source["mask_span_beams"]) * beam
    radius = ellipse_radius(east, north, geometry["east_arcsec"], geometry["north_arcsec"], geometry["q"], geometry["pa_deg"])
    pa = np.deg2rad(geometry["pa_deg"])
    dx, dy = east - geometry["east_arcsec"], north - geometry["north_arcsec"]
    az = (np.arctan2((dx * np.cos(pa) - dy * np.sin(pa)) / geometry["q"], dx * np.sin(pa) + dy * np.cos(pa)) + np.pi) / (2*np.pi)
    corrected = flux - PIXEL_AREA * np.array(backgrounds)[None, :]
    rows = []
    for inner in np.arange(0., halfspan, beam):
        outer = inner + beam
        if outer > halfspan + 1e-9:
            break
        select = (radius >= inner) & (radius < outer)
        area = np.pi * geometry["q"] * (outer**2 - inner**2)
        n = int(select.sum())
        row = dict(name=source["name"], inner_arcsec=inner, outer_arcsec=outer,
                   centre_arcsec=(inner + outer)/2, valid_pixels=n, coverage=n*PIXEL_AREA/area)
        for k, band in enumerate("grz"):
            if n:
                values = corrected[select, k] / PIXEL_AREA
                sector_means = []
                for m in range(8):
                    sub = select & (az >= m / 8.) & (az < (m+1) / 8.)
                    if sub.any():
                        sector_means.append(float(np.mean(corrected[sub, k] / PIXEL_AREA)))
                row.update({f"{band}_mean_nmgy_arcsec2":float(np.mean(values)),
                            f"{band}_median_nmgy_arcsec2":float(np.median(values)),
                            f"{band}_formal_error":float(np.sqrt(np.sum(variance[select,k])) / (n*PIXEL_AREA)),
                            f"{band}_sector_std":float(np.std(sector_means))})
        rows.append(row)
    return rows


def main(audit, matches_file, native_manifest, ancillary_manifest, native_dir, ancillary_dir, expected):
    source_by_name = {r["name"]: r for r in read(audit)}
    native = read(native_manifest)
    assets = {(r["brick"], r["product"]):r for r in read(ancillary_manifest)}
    matches = defaultdict(list)
    for row in read(matches_file):
        matches[row["name"]].append(row)
    if len(native) != expected:
        raise ValueError("Native optical acquisition list changed")
    results, all_fits, all_profiles = [], [], []
    for receipt in native:
        source = source_by_name[receipt["name"]]
        row = dict(name=source["name"], team_release=source["team_release"], status=receipt["status"], detail=receipt["detail"])
        if receipt["status"] != "downloaded":
            results.append(row)
            continue
        try:
            east, north, flux, variance, psf, primary_count = load_native(source, receipt, assets, native_dir, ancillary_dir)
            if not np.isfinite(list(psf.values())).all():
                raise ValueError("Invalid PSF measurements")
            radius = min(0.5 * float(source["mask_span_beams"]) * float(source["beam_major_arcsec"]),
                         int(receipt["size_pixels"]) * PIXEL * .45)
            x, y, grids = coarse_images(east, north, flux, radius + 45.)
            near = [r for r in matches[source["name"]] if float(r["separation_arcsec"]) <= 45.]
            hint = None
            if len(near) == 1 and len(matches[source["name"]]) == 1:
                match = near[0]
                offset_e = ((float(match["ra"]) - float(source["ra"]) + 180.) % 360. - 180.) * 3600 * math.cos(math.radians(float(source["dec"])))
                offset_n = (float(match["dec"]) - float(source["dec"])) * 3600
                hint = (offset_e, offset_n, float(match["k_ba"] or "nan"), float(match["k_phi"] or "nan"))
                if not np.isfinite(hint).all():
                    hint = None
            seed = seed_geometry(x, y, grids[1], radius, hint)
            initial = optical_fit(x, y, grids[1], radius, max(3*psf["r"], COARSE), seed, "r_full_excluding_psf")
            fit_seed = (initial["east_arcsec"], initial["north_arcsec"], initial["q"], initial["pa_deg"], initial["scale_arcsec"])
            outer_inner = max(3*max(psf.values()), 0.5*initial["scale_arcsec"], COARSE)
            fits_by_band = {band:optical_fit(x, y, grids[k], radius, outer_inner, fit_seed, f"{band}_outer") for k, band in enumerate("grz")}
            fits_all = [initial, *fits_by_band.values()]
            reference = fits_by_band["r"]
            for fit in fits_all:
                all_fits.append(dict(name=source["name"], **fit))
            i_values = [fit["inclination_deg"] for fit in fits_all]
            centre_spread = max(np.hypot(fit["east_arcsec"]-reference["east_arcsec"], fit["north_arcsec"]-reference["north_arcsec"]) for fit in fits_all)
            pa_spread = max(angle_difference(fit["pa_deg"], reference["pa_deg"]) for fit in fits_all)
            measured = profiles(source, east, north, flux, variance, reference,
                                [fits_by_band[b]["background_nmgy_arcsec2"] for b in "grz"])
            all_profiles.extend(measured)
            row.update(status="profile_measured", detail="", images_valid_pixels=len(east), primary_pixels=primary_count,
                       psf_g_arcsec=psf["g"], psf_r_arcsec=psf["r"], psf_z_arcsec=psf["z"],
                       q_r=reference["q"], pa_r_deg=reference["pa_deg"], east_r_arcsec=reference["east_arcsec"], north_r_arcsec=reference["north_arcsec"],
                       inclination_r_deg=reference["inclination_deg"], inclination_min=min(i_values), inclination_max=max(i_values),
                       centre_spread_arcsec=centre_spread, pa_spread_deg=pa_spread,
                       fit_variants_success=sum(fit["fit_success"] for fit in fits_all),
                       profile_annuli=len(measured), min_coverage=min((p["coverage"] for p in measured), default=0.),
                       max_coverage=max((p["coverage"] for p in measured), default=0.))
        except (ValueError, KeyError, OSError, FloatingPointError) as error:
            row.update(status="measurement_pending", detail=str(error))
        results.append(row)
        print(source["name"], row["status"], row.get("inclination_r_deg", ""), row.get("min_coverage", ""), row["detail"], flush=True)
    write(Path("geometry_summary.csv"), results)
    write(Path("geometry_fits.csv"), all_fits)
    write(Path("stellar_profiles.csv"), all_profiles)
    measured = [r for r in results if r["status"] == "profile_measured"]
    print(f"{len(measured)} / {len(native)} native optical sources have preliminary profiles")
    print("No final galaxy eligibility assigned. Formal pixel errors omit correlated calibration and resampling noise.")
    if not measured:
        raise RuntimeError("No optical profiles measured")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("audit", "matches_file", "native_manifest", "ancillary_manifest", "native_dir", "ancillary_dir"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--expected", type=int, default=19)
    main(**vars(parser.parse_args()))
