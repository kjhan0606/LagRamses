"""Prepare the LITTLE THINGS DDO 52 cube and assess its tilted-ring refit."""

import argparse
import csv
import json
from pathlib import Path
import re
from zipfile import ZipFile

from astropy import units as u
from astropy.coordinates import FK5, SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.optimize import least_squares

from ddo52_feature_score import MEMBER, PRIMARY, speed_contrast
from ngc2403_radial_contrast import contrast_weights


RADII = np.arange(9.0, 109.0, 9.0)
SYSTEMIC_KMS = 396.2
PUBLISHED_ANGLES = (55.1, 6.5)  # Iorio et al. Table 2, representative angles
CUBE_FILENAME = "natural_crop.fits"
PARAM_FILENAME = "natural.par"


def clean_beam(header):
    """Read the restoring beam from the final AIPS CLEAN history card."""
    for line in reversed(header.get("HISTORY", ())):
        if "CLEAN" not in line:
            continue
        parts = re.search(r"BMAJ=\s*(\S+)\s+BMIN=\s*(\S+)\s+BPA=\s*(\S+)", line)
        if parts:
            beam = np.array(parts.groups(), dtype=float)
            if np.isfinite(beam).all() and beam[0] >= beam[1] > 0:
                return beam
    raise ValueError("The natural cube has no valid AIPS CLEAN restoring beam")


def line_free_noise(cube, velocity):
    # Retain both ends of the spectrum, omitting the edges and channels
    # within 90 km/s of the nominal centre. Off-line samples diagnose noise;
    # the offset is not a mask or a substitute for inspecting the spectrum.
    selected = np.abs(velocity - SYSTEMIC_KMS) >= 90
    selected[:4] = selected[-4:] = False
    samples = {}
    sigmas = {}
    for index in np.flatnonzero(selected):
        plane = np.asarray(cube[index], dtype=float)
        centred = plane - np.nanmedian(plane)
        sigma = 1.4826 * np.nanmedian(np.abs(centred))
        if np.isfinite(sigma) and sigma > 0:
            sigmas[str(index)] = float(sigma)
            samples[int(index)] = np.where(np.abs(centred) < 5 * sigma, centred / sigma, np.nan)
    if len(samples) < 8:
        raise ValueError("Too few finite off-line channels for a noise diagnostic")
    correlations = {}
    for lag in (1, 2, 3):
        values = []
        for index, first in samples.items():
            if index + lag in samples:
                second = samples[index + lag]
                valid = np.isfinite(first) & np.isfinite(second)
                if valid.sum() > 100:
                    values.append(np.corrcoef(first[valid], second[valid])[0, 1])
        if not values or not np.isfinite(values).all():
            raise ValueError(f"No valid off-line noise correlation at lag {lag}")
        correlations[str(lag)] = dict(median=float(np.median(values)), channel_pairs=len(values))
    return dict(
        channels_zero_based=list(samples), robust_channel_rms_jy_beam=sigmas,
        median_channel_rms_jy_beam=float(np.median(list(sigmas.values()))),
        spectral_noise_correlations=correlations,
    )


def prepare(source, out, threads, fixed_geometry=False):
    out = out.resolve()
    out.mkdir()
    centre = SkyCoord("08h28m28.5s +41d51m21s", frame=FK5(equinox="J2000"))
    with fits.open(source, memmap=True) as hdus:
        original = hdus[0].header
        wcs = WCS(original).sub(["longitude", "latitude", "spectral"])
        if hdus[0].shape != (1, 104, 1024, 1024) or original["BUNIT"] != "JY/BEAM":
            raise ValueError("Unexpected LITTLE THINGS cube axes or flux unit")
        x, y = (float(value) for value in wcs.celestial.world_to_pixel(centre))
        left, bottom = int(round(x)) - 256, int(round(y)) - 256
        if min(left, bottom) < 0 or max(left, bottom) + 512 > 1024:
            raise ValueError("The spatial crop is outside the cube")
        cube = hdus[0].data[0, :, bottom:bottom+512, left:left+512]
        if np.isinf(cube).any():
            raise ValueError("The natural cube contains infinite fluxes")
        header = wcs.to_header()
        header["CRPIX1"] -= left
        header["CRPIX2"] -= bottom
        for key, value in zip(("BMAJ", "BMIN", "BPA"), clean_beam(original)):
            header[key] = float(value)
        header["BUNIT"] = original["BUNIT"]
        header["OBJECT"] = "DDO52"
        sub = WCS(header)
        px, py = sub.celestial.world_to_pixel(centre)
        np.testing.assert_allclose([px, py], [x-left, y-bottom], rtol=0, atol=1e-6)
        axis = np.arange(cube.shape[0], dtype=float)
        velocity = sub.spectral.pixel_to_world(axis).to_value(u.km / u.s)
        np.testing.assert_allclose(
            velocity, wcs.spectral.pixel_to_world(axis).to_value(u.km / u.s), rtol=0, atol=1e-7,
        )
        fits.PrimaryHDU(cube, header).writeto(out / CUBE_FILENAME, checksum=True)
        report = dict(
            shape=list(cube.shape), lower_left_zero_based=[left, bottom],
            centre_zero_based=[float(px), float(py)],
            projected_half_width_arcsec=(256 * 3600 * np.abs(sub.wcs.cdelt[:2])).tolist(),
            beam_arcsec=[3600 * header["BMAJ"], 3600 * header["BMIN"]],
            beam_pa_deg=header["BPA"], spectral_axis=header["CTYPE3"],
            spectral_frame=header["SPECSYS"], channel_velocity_km_s=velocity.tolist(),
            off_line_noise=line_free_noise(cube, velocity),
        )
    (out / "cube_input.json").write_text(json.dumps(report, indent=2) + "\n")

    # The explicit list bypasses changes in how 3DBarolo locates its first ring.
    # INC=0 and PA=0 are the degrees of the regularization polynomials.
    angles_deg = PUBLISHED_ANGLES if fixed_geometry == "published" else (51, 5)
    parameters = f"""FITSFILE {out / CUBE_FILENAME}
OUTFOLDER {out / 'fit'}
THREADS {threads}
3DFIT true
RADII 9~108:9
STARTRAD 0
XPOS {px:.6f}
YPOS {py:.6f}
DISTANCE 10.3
VSYS {SYSTEMIC_KMS}
INC {angles_deg[0]}
PA {angles_deg[1]}
Z0 2.00257
VROT 30
VDISP 8
LTYPE 1
FREE VROT VDISP{"" if fixed_geometry else " INC PA"}
NORM LOCAL
FTYPE 2
WFUNC 1
CDENS 10
NV 200
TOL 1E-3
MASK SMOOTH
FACTOR 2
BLANKCUT 2.5
SIDE B
TWOSTAGE {"false" if fixed_geometry else "true"}
REGTYPE INC=0 PA=0
BWEIGHT 1
DELTAINC 40
DELTAPA 80
FLAGERRORS true
LINEAR 0.424
ADRIFT false
PLOTS false
SHOWBAR false
"""
    (out / PARAM_FILENAME).write_text(parameters)


def load_rings(path, cols, radius_column):
    values = np.loadtxt(path, usecols=cols, ndmin=2)
    if values.shape != (len(RADII), len(cols)) or not np.isfinite(values).all():
        raise ValueError(f"{path} has missing, extra or nonfinite fitted rings")
    np.testing.assert_array_equal(values[:, radius_column], RADII)
    return values


def pressure_support(radii, density, dispersion):
    """Fit Iorio's cored exponential to Sigma times the regularized dispersion squared."""
    if not np.all((density > 0) & (dispersion > 0)):
        raise ValueError("The pressure fit needs positive surface densities and dispersions")
    sigma = float(np.median(dispersion))
    log_pressure = np.log(density * sigma**2)

    def residual(params):
        amplitude, log_core, log_scale = params
        return amplitude - np.logaddexp(log_core, radii / np.exp(log_scale)) - log_pressure

    result = least_squares(
        residual, (log_pressure[0], 0.0, np.log(np.median(radii))),
        bounds=([-np.inf, -20, np.log(1.0)], [np.inf, 20, np.log(1000.0)]),
    )
    if not result.success:
        raise ValueError("The pressure fit did not converge")
    _, log_core, log_scale = result.x
    scale = np.exp(log_scale)
    t = radii / scale
    pressure_squared = sigma**2 * t * np.exp(t - np.logaddexp(log_core, t))
    return pressure_squared, dict(
        dispersion_km_s=sigma, core_arcsec=float(np.exp(log_core)), scale_arcsec=float(scale),
        rms_log_pressure_residual=float(np.sqrt(np.mean(result.fun**2))),
        at_parameter_bound=bool(np.any(result.active_mask)),
    )


def read_fit_stage(path):
    # The pinned fitter omits failed rings. Preserve their positions instead
    # of accepting the unphysical optimizer values in optional BADOUT rows.
    fitted = {}
    with path.open() as rings_file:
        for row in rings_file:
            if not row.strip() or row.startswith("#"):
                continue
            radius, speed_kms, dispersion_kms, inc_deg, pa_deg = map(float, row.split()[1:6])
            if radius not in RADII or radius in fitted:
                raise ValueError(f"Unexpected or duplicate fitted radius {radius}")
            fitted[radius] = [speed_kms, dispersion_kms, inc_deg, pa_deg]
    angles = RADII
    speed, dispersion, inc, pa = np.array([fitted.get(radius, [np.nan]*4) for radius in angles]).T
    good = np.isfinite(speed) & (speed > 0) & np.isfinite(dispersion) & (dispersion > 0)
    good &= np.isfinite(inc) & (inc > 0) & (inc < 90) & np.isfinite(pa)
    return speed, dispersion, inc, pa, good


def summarize(out, published_archive, fixed_geometry=False):
    fit = out / "fit"
    angles = RADII
    # 3DBarolo 1.8 regularizes the first-stage geometry across all radii.
    # A missing first-stage row can therefore affect other recovered rings.
    first = read_fit_stage(fit / "rings_final1.txt")
    _, _, initial_inc, initial_pa, initial_good = first
    if fixed_geometry:
        if (fit / "rings_final2.txt").exists():
            raise ValueError("Unexpected second stage in fixed-geometry run")
        speed, dispersion, inc, pa, good = first
        angles_deg = PUBLISHED_ANGLES if fixed_geometry == "published" else (51, 5)
        np.testing.assert_allclose(inc[good], angles_deg[0], atol=0.002, rtol=0)
        np.testing.assert_allclose(pa[good], angles_deg[1], atol=0.002, rtol=0)
    else:
        speed, dispersion, inc, pa, good = read_fit_stage(fit / "rings_final2.txt")
    if good.any() and np.any(np.ptp(np.stack([inc[good], pa[good]]), axis=1) > 0.002):
        raise ValueError("The final geometry is not constant")
    speed[~good] = np.nan
    dispersion[~good] = np.nan
    with ZipFile(published_archive) as archive, archive.open(MEMBER) as stream:
        published = np.loadtxt(stream)
    np.testing.assert_array_equal(published[:, 0], angles)

    using_published_drift = np.hypot(speed, published[:, 4])
    fields = {
        "radius_arcsec": angles, "usable_first_stage": initial_good, "usable_refit": good,
        "inc_first_stage_deg": initial_inc, "pa_first_stage_deg": initial_pa,
        "vrot_refit_km_s": speed, "dispersion_refit_km_s": dispersion,
        "inc_refit_deg": inc, "pa_refit_deg": pa, "vrot_published_km_s": published[:, 2],
        "vrot_published_sigma_km_s": published[:, 3], "dispersion_published_km_s": published[:, 8],
        "vcirc_published_km_s": published[:, 6], "vcirc_published_sigma_km_s": published[:, 7],
        "vadrift_published_km_s": published[:, 4],
        "vcirc_using_published_drift_km_s": using_published_drift,
    }
    released_drift2, released_pressure = pressure_support(angles, published[:, 10], published[:, 8])
    fields["vadrift_same_recipe_published_inputs_km_s"] = np.sqrt(released_drift2)
    fields["vcirc_same_recipe_published_inputs_km_s"] = np.sqrt(published[:, 2]**2 + released_drift2)
    try:
        _, pixels, density, blank_pixels, density_with_blanks = load_rings(
            fit / "densprof.txt", (0, 6, 9, 10, 12), 0,
        ).T
        if np.any(pixels + blank_pixels <= 0):
            raise ValueError("Some fitted rings have no measured profile area")
        fields["mask_area_fraction"] = pixels / (pixels + blank_pixels)
        fields["density_face_on_profile_units"] = density
        fields["density_face_on_including_blanks_profile_units"] = density_with_blanks
        if not np.all(good):
            raise ValueError("At least one ring has no usable final fit")
        drift2, pressure_fit = pressure_support(angles, density, dispersion)
    except (OSError, ValueError, AssertionError) as error:
        pressure_fit = dict(status="unavailable", reason=str(error))
    else:
        pressure_fit["status"] = "fitted"
        fields["vadrift_refit_km_s"] = np.sqrt(drift2)
        fields["vcirc_refit_km_s"] = np.sqrt(speed**2 + drift2)
    with (out / "comparison.csv").open("x", newline="") as outfile:
        writer = csv.writer(outfile)
        writer.writerow(fields)
        writer.writerows(
            [value if np.isfinite(value) else "" for value in row]
            for row in zip(*fields.values())
        )
    _, (weights,) = contrast_weights(np.log10(PRIMARY), 1)
    selected = np.isin(angles, PRIMARY)
    curvature = {
        key: (speed_contrast(value[selected], weights) if np.isfinite(value[selected]).all() else None)
        for key, value in fields.items()
        if key.startswith(("vrot_", "vcirc_")) and "_sigma_" not in key
    }
    delta_rotation = speed[good] - published[good, 2]
    report = dict(
        primary_arcsec=list(PRIMARY), primary_curvature_dex=curvature, pressure_fit=pressure_fit,
        failed_first_stage_arcsec=angles[~initial_good].tolist(),
        failed_refit_arcsec=angles[~good].tolist(),
        geometry_mode=("published" if fixed_geometry == "published" else "fixed") if fixed_geometry else "regularized",
        complete_recovery=bool(initial_good.all() and good.all()),
        complete_two_stage_recovery=None if fixed_geometry else bool(initial_good.all() and good.all()),
        pressure_fit_to_published_inputs=released_pressure,
        max_abs_rotation_difference_km_s=float(np.max(np.abs(delta_rotation))) if good.any() else None,
        rms_rotation_difference_km_s=float(np.sqrt(np.mean(delta_rotation**2))) if good.any() else None,
    )
    with (out / "comparison.json").open("x") as outfile:
        json.dump(report, outfile, indent=2, allow_nan=False)
        outfile.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subcommands = parser.add_subparsers(dest="command", required=True)
    prep = subcommands.add_parser("prepare")
    prep.add_argument("cube", type=Path)
    prep.add_argument("output", type=Path)
    prep.add_argument("--threads", required=True, type=int, choices=range(1, 5))
    score = subcommands.add_parser("summarize")
    score.add_argument("output", type=Path)
    score.add_argument("iorio_archive", type=Path)
    for command in (prep, score):
        command.add_argument("--fixed-geometry", nargs="?", const="fixed", choices=("fixed", "published"))
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.cube, args.output, args.threads, args.fixed_geometry)
    else:
        summarize(args.output, args.iorio_archive, args.fixed_geometry)


if __name__ == "__main__":
    main()
