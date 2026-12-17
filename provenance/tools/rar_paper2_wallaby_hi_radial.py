"""Fit beam-convolved nonnegative H I profiles on independent optical geometries."""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import nnls
from scipy.signal import fftconvolve

from rar_paper2_wallaby_optical_geometry import ellipse_radius, offsets, verified, write

SIGMA_COEFF = 2.12
CHANNEL_HZ = 18518.5185
OVERSAMPLE = 3


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def read_maps(source, moments, counts, mom_dir, chan_dir):
    key = source["name"]
    mom, chan = moments[key], counts[key]
    if mom["status"] != "downloaded" or chan["status"] != "downloaded":
        raise ValueError("Missing integrated-intensity or channel-count image")
    if mom["team_release"] != chan["team_release"] or mom["team_release"] != source["team_release"]:
        raise ValueError("Inconsistent source-release identities")
    image, header = fits.getdata(verified(mom_dir / mom["file"], mom), header=True)
    selected, selected_header = fits.getdata(verified(chan_dir / chan["file"], chan), header=True)
    image = np.asarray(image.squeeze(), dtype=float)
    selected = np.asarray(selected.squeeze(), dtype=float)
    if image.ndim != 2 or image.shape != selected.shape:
        raise ValueError("Channel counts do not match moment-zero image extent")
    if header.get("BUNIT", "").lower().replace(" ", "") != "jy/beam*hz":
        raise ValueError("Unknown moment-zero unit")
    wcs = WCS(header).celestial
    count_wcs = WCS(selected_header).celestial
    yy = np.array([0, image.shape[0]-1, image.shape[0]/2])
    xx = np.array([0, image.shape[1]-1, image.shape[1]/2])
    ra, dec = wcs.pixel_to_world_values(xx, yy)
    ra2, dec2 = count_wcs.pixel_to_world_values(xx, yy)
    if not np.allclose(ra, ra2, atol=1e-7, rtol=0) or not np.allclose(dec, dec2, atol=1e-7, rtol=0):
        raise ValueError("Channel count and integrated-intensity WCS mismatch")
    valid = np.isfinite(image) & np.isfinite(selected) & (selected > 0)
    if np.count_nonzero(valid) < 30:
        raise ValueError("Insufficient selected-channel support")
    beam_major, beam_minor = (float(header[k]) * 3600. for k in ("BMAJ", "BMIN"))
    beam_pa = float(header["BPA"])
    matrix = wcs.pixel_scale_matrix * 3600.
    pixel_area = abs(np.linalg.det(matrix))
    area = np.pi / (4*np.log(2)) * beam_major * beam_minor
    if not (0 < beam_minor <= beam_major and pixel_area > 0):
        raise ValueError("Invalid beam or pixel area")
    yy, xx = np.indices(image.shape)
    east, north = offsets(wcs, xx, yy, float(source["ra"]), float(source["dec"]))
    return dict(image=image, count=selected, valid=valid, wcs=wcs, matrix=matrix,
                pixel_area=pixel_area, beam_area=area, beam_major=beam_major, beam_minor=beam_minor,
                beam_pa=beam_pa, east=east, north=north)


def kernel(data):
    matrix = data["matrix"]
    scale = np.sqrt(data["pixel_area"]) / OVERSAMPLE
    half = int(np.ceil(5 * data["beam_major"] / (2.355 * scale)))
    coordinate = np.arange(-half, half+1, dtype=float) / OVERSAMPLE
    yy, xx = np.meshgrid(coordinate, coordinate, indexing="ij")
    east = matrix[0, 0]*xx + matrix[0, 1]*yy
    north = matrix[1, 0]*xx + matrix[1, 1]*yy
    pa = np.deg2rad(data["beam_pa"])
    along = east*np.sin(pa) + north*np.cos(pa)
    across = east*np.cos(pa) - north*np.sin(pa)
    psf = np.exp(-.5*((along/(data["beam_major"]/2.35482))**2 + (across/(data["beam_minor"]/2.35482))**2))
    return psf / psf.sum(), math.ceil(half / OVERSAMPLE) + 2


def design(source, data, geometry):
    qgas = np.cos(np.deg2rad(float(geometry["inclination_deg"])))
    if not .08 < qgas <= 1:
        raise ValueError("Optical inclination unsuitable for a thin gas projection")
    east0, north0, pa = (float(geometry[key]) for key in ("east_arcsec", "north_arcsec", "pa_deg"))
    radius = ellipse_radius(data["east"], data["north"], east0, north0, qgas, pa)
    beam = data["beam_major"]
    spacing = beam / 2
    observed_max = float(radius[data["valid"]].max())
    # The artificial outer boundary lies beyond measured support, and its
    # extrapolated loss of signal cannot define a supported isophotal diameter.
    nodes = np.arange(0., observed_max + 2*beam/qgas + spacing, spacing)
    psf, pad = kernel(data)
    ny, nx = data["image"].shape
    subx = (np.arange((nx + 2*pad)*OVERSAMPLE) + 0.5)/OVERSAMPLE - pad - .5
    suby = (np.arange((ny + 2*pad)*OVERSAMPLE) + 0.5)/OVERSAMPLE - pad - .5
    yy, xx = np.meshgrid(suby, subx, indexing="ij")
    east, north = offsets(data["wcs"], xx, yy, float(source["ra"]), float(source["dec"]))
    radial = ellipse_radius(east, north, east0, north0, qgas, pa)
    columns = []
    start = pad*OVERSAMPLE
    for node in nodes[:-1]:
        basis = np.maximum(1 - np.abs(radial-node)/spacing, 0.) / qgas
        convolved = fftconvolve(basis, psf, mode="same")
        region = convolved[start:start+ny*OVERSAMPLE, start:start+nx*OVERSAMPLE]
        averaged = region.reshape(ny, OVERSAMPLE, nx, OVERSAMPLE).mean(axis=(1,3))
        columns.append(averaged[data["valid"]])
    matrix = np.column_stack(columns)
    curvature = np.diff(np.eye(len(nodes)), n=2, axis=0)[:, :-1]
    return nodes, matrix, curvature, radius, qgas


def threshold_crossing(nodes, values, radius, valid, qgas, data):
    changes = np.flatnonzero((values[:-1] >= 1.) & (values[1:] < 1.))
    if not len(changes):
        return dict(diameter_arcsec=np.nan, diameter_beams=np.nan, coverage_at_crossing=0.,
                    count_crossings=0, supported_crossing=0)
    index = changes[-1]
    crossing = nodes[index] + (nodes[index+1]-nodes[index]) * (values[index]-1.)/(values[index]-values[index+1])
    beam = data["beam_major"]
    low, high = max(0., crossing-beam/2), crossing+beam/2
    annulus = (radius >= low) & (radius < high) & valid
    area = np.pi*qgas*(high**2-low**2)
    coverage = np.count_nonzero(annulus)*data["pixel_area"]/area
    supported = (crossing <= radius[valid].max()) and coverage >= .5
    return dict(diameter_arcsec=2*crossing, diameter_beams=2*crossing/beam,
                coverage_at_crossing=coverage, count_crossings=len(changes), supported_crossing=int(supported))


def fit_profile(source, data, calibration, quality, geometry, prepared, correction, strength, variant):
    nodes, matrix, curvature, radius, qgas = prepared
    valid = data["valid"]
    redshift = float(source["redshift"])
    factor = SIGMA_COEFF * (1+redshift)**4 / data["beam_area"]
    scale = float(calibration["f_sum_corr"])/float(calibration["f_sum"]) if correction else 1.
    observed = data["image"][valid] * factor * scale
    rms = float(quality["rms"])
    if not np.isfinite(rms) or rms <= 0:
        raise ValueError("Missing positive local RMS")
    # First-order thermal-noise approximation with a beam-area effective weight.
    # Channel correlations and mask selection need a later cube-level calibration.
    noise = rms * CHANNEL_HZ * np.sqrt(data["count"][valid]) * factor * scale
    weight = np.sqrt(data["pixel_area"]/data["beam_area"]) / noise
    relative_penalty = strength / np.median(noise)
    a = np.vstack((matrix*weight[:,None], curvature*relative_penalty))
    b = np.concatenate((observed*weight, np.zeros(curvature.shape[0])))
    solution, _ = nnls(a, b, maxiter=10*matrix.shape[1])
    model = matrix @ solution
    density = np.r_[solution, 0.]
    result = dict(name=source["name"], variant=variant, geometry=geometry["variant"],
                  inclination_deg=float(geometry["inclination_deg"]), gas_axis_ratio=qgas,
                  flux_scale=scale, curvature_strength=strength, selected_pixels=int(valid.sum()),
                  beam_count_approx=valid.sum()*data["pixel_area"]/data["beam_area"],
                  weighted_rms_sigma=float(np.sqrt(np.mean(((model-observed)/noise)**2))),
                  peak_faceon_sigma=float(density.max()), observed_radius_max_arcsec=float(radius[valid].max()))
    result.update(threshold_crossing(nodes, density, radius, valid, qgas, data))
    rows = [dict(name=source["name"], variant=variant, radius_arcsec=r, sigma_hi_msun_pc2=d)
            for r,d in zip(nodes, density, strict=True)]
    return result, rows


def main(audit, geom_summary, geom_fits, flux, quality, mom_manifest, chan_manifest, mom_dir, chan_dir):
    sources = {r["name"]:r for r in read(audit)}
    summaries = read(geom_summary)
    geometries = {(r["name"],r["variant"]):r for r in read(geom_fits)}
    calibration = {(r["name"],r["team_release"]):r for r in read(flux)}
    source_quality = {(r["name"],r["team_release"]):r for r in read(quality)}
    moments = {r["name"]:r for r in read(mom_manifest)}
    counts = {r["name"]:r for r in read(chan_manifest)}
    all_fits, all_profiles, results = [], [], []
    for row in summaries:
        source = sources[row["name"]]
        key = source["name"], source["team_release"]
        q = source_quality[key]
        summary = dict(name=source["name"], team_release=source["team_release"],
                       qflag=q["qflag"], source_comments=q["comments"], status=row["status"], detail="",
                       optical_inc_r=row.get("inclination_r_deg", ""), min_optical_coverage=row.get("min_coverage", ""))
        if row["status"] != "profile_measured":
            results.append(summary)
            continue
        # The model fit is a pre-velocity diagnostic for all available optical profiles.
        # No galaxy is dropped solely because one inclination variant is outside the science interval.
        try:
            data = read_maps(source, moments, counts, mom_dir, chan_dir)
            variants = (("r_outer", True, 1., "nominal"), ("r_outer", True, .3, "weaker_smoothing"),
                        ("r_outer", True, 3., "stronger_smoothing"), ("r_outer", False, 1., "original_flux"),
                        ("g_outer", True, 1., "g_geometry"), ("z_outer", True, 1., "z_geometry"),
                        ("r_full_excluding_psf", True, 1., "r_full_geometry"))
            prepared = {}
            per_galaxy = []
            for g, correction, strength, label in variants:
                geometry = geometries[(source["name"],g)]
                if g not in prepared:
                    prepared[g] = design(source, data, geometry)
                fit, profile = fit_profile(source, data, calibration[key], q, geometry, prepared[g], correction, strength, label)
                per_galaxy.append(fit)
                all_fits.append(fit)
                all_profiles.extend(profile)
            nominal = per_galaxy[0]
            supported = [r for r in per_galaxy if r["supported_crossing"]]
            optical_pass = (float(row["inclination_min"]) >= 35 and float(row["inclination_max"]) <= 75
                            and float(row["min_coverage"]) >= .8 and int(row["fit_variants_success"]) == 4)
            summary.update(status="hi_profile_measured", supported_variants=len(supported),
                           nominal_diameter_beams=nominal["diameter_beams"],
                           nominal_crossing_coverage=nominal["coverage_at_crossing"],
                           minimum_supported_diameter_beams=min((r["diameter_beams"] for r in supported), default=np.nan),
                           maximum_supported_diameter_beams=max((r["diameter_beams"] for r in supported), default=np.nan),
                           optical_provisional_pass=int(optical_pass),
                           all_variants_supported_six_beams=int(len(supported)==len(variants) and all(r["diameter_beams"]>=6 for r in supported)))
        except (ValueError, KeyError, OSError, RuntimeError, FloatingPointError) as error:
            summary.update(status="hi_profile_pending", detail=str(error))
        results.append(summary)
        print(summary["name"], summary["status"], summary.get("nominal_diameter_beams", ""),
              summary.get("supported_variants", ""), summary.get("all_variants_supported_six_beams", ""), summary["detail"], flush=True)
    write(Path("hi_summary.csv"), results)
    write(Path("hi_fits.csv"), all_fits)
    write(Path("hi_profiles.csv"), all_profiles)
    success = [r for r in results if r["status"] == "hi_profile_measured"]
    print(f"{len(success)} / {len(summaries)} galaxies have all seven HI profile variants")
    print("Both provisional optical and supported HI criteria", sum(r["optical_provisional_pass"] and r["all_variants_supported_six_beams"] for r in success))
    print("The crossing coverage and noise weights are provisional; no final galaxy eligibility is assigned.")
    if not success:
        raise RuntimeError("No H I profile variants completed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("audit", "geom_summary", "geom_fits", "flux", "quality", "mom_manifest", "chan_manifest", "mom_dir", "chan_dir"):
        parser.add_argument(name, type=Path)
    main(**vars(parser.parse_args()))
