"""Compare signed DDO 52 H I profiles at the natural cube's angular resolution."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.signal import fftconvolve

from ddo52_baryon_inputs import DISTANCE_MPC, disc_plane_arcsec
from ddo154_hi_annuli import HI_MASS_PER_FLUX
from ddo52_fixed_field import PRIMARY
from ngc2403_radial_contrast import contrast_weights
from sparc_feature_power import sha256


ARCHIVE = Path(__file__).resolve().parents[1] / "results/rar_feature_sample_20261203"
NATURAL = "DDO52_NA_X0_P_R.FITS"
ROBUST = "DDO52_R_X0_P_R.FITS"


def beam_covariance(meta):
    """Gaussian variance in (east, north) arcseconds, for PA east of north."""
    theta = np.deg2rad(meta["beam_pa_deg"])
    axes = np.array([[np.sin(theta), np.cos(theta)], [np.cos(theta), -np.sin(theta)]])
    variances = np.square(meta["beam_arcsec"]) / (8 * np.log(2))
    return (axes * variances) @ axes.T


def matching_kernel(cov_world, pixel_matrix):
    inv = np.linalg.inv(pixel_matrix)
    cov = inv @ cov_world @ inv.T
    eigenvalues = np.linalg.eigvalsh(cov)
    if eigenvalues[0] <= 0:
        raise ValueError("Target beam requires deconvolution")
    extent = int(np.ceil(7 * np.sqrt(eigenvalues[-1])))
    y, x = np.mgrid[-extent:extent+1, -extent:extent+1]
    xy = np.stack((x, y), axis=-1)
    weights = np.exp(-0.5 * np.einsum("...i,ij,...j->...", xy, np.linalg.inv(cov), xy))
    weights /= weights.sum()
    actual = np.einsum("n,ni,nj->ij", weights.ravel(), xy.reshape(-1, 2), xy.reshape(-1, 2))
    np.testing.assert_allclose(actual, cov, rtol=1e-6, atol=1e-8)
    return weights


def gas_contrast(angles, sigma):
    selection = np.isin(angles, PRIMARY)
    np.testing.assert_array_equal(angles[selection], PRIMARY)
    values = sigma[selection]
    if not np.all(np.isfinite(values) & (values > 0)):
        raise ValueError("Nonpositive H I surface density in a primary ring")
    _, (weights,) = contrast_weights(np.log10(PRIMARY), 1)
    return float(weights @ np.log10(values))


def measure(map_directory):
    meta = {row["file"]: row for row in json.loads((ARCHIVE / "ddo52_maps.json").read_text())}
    with (ARCHIVE / "ddo52_rings.csv").open() as f:
        rows = list(csv.DictReader(f))
    # The natural image is already at the target resolution. Reuse its measured rings.
    profiles = {}
    intervals = {}
    for name in (NATURAL, ROBUST):
        source = [row for row in rows if row["map"] == name]
        intervals[name] = np.array([[float(row[key]) for key in
                                     ("radius_arcsec", "inner_arcsec", "outer_arcsec")] for row in source])
        profiles[name] = np.array([float(row["sigma_hi_msun_pc2"]) for row in source])
    np.testing.assert_array_equal(intervals[NATURAL], intervals[ROBUST])
    angles, inner, outer = intervals[NATURAL].T

    path = map_directory / ROBUST
    if sha256(path) != meta[ROBUST]["sha256"]:
        raise ValueError("Unexpected robust moment-zero map")
    with fits.open(path) as hdul:
        h = hdul[0].header
        data = np.asarray(hdul[0].data.squeeze(), dtype=float)
        wcs = WCS(h).celestial
    meta_r = meta[ROBUST]
    if list(data.shape) != meta_r["shape"] or h["BUNIT"].strip() != "JY/B*M/S" or not np.isfinite(data).all():
        raise ValueError("Unexpected robust map geometry, units or nonfinite samples")
    matrix = wcs.pixel_scale_matrix * 3600
    beam_area = np.pi * np.prod(meta_r["beam_arcsec"]) / (4 * np.log(2))
    flux = data * (abs(np.linalg.det(matrix)) / (1000 * beam_area))  # Jy km/s per pixel
    covariance = beam_covariance(meta[NATURAL]) - beam_covariance(meta_r)
    kernel = matching_kernel(covariance, matrix)
    matched = fftconvolve(flux, kernel, mode="same")
    np.testing.assert_allclose([flux.sum(), matched.sum()], meta_r["signed_flux_jy_km_s"], rtol=1e-10)
    y, x = np.indices(data.shape)
    radius = np.hypot(*disc_plane_arcsec(wcs, x, y))
    area_pc2 = np.pi * (outer**2 - inner**2) * (DISTANCE_MPC * 1e6 * np.deg2rad(1/3600))**2
    scale = HI_MASS_PER_FLUX * DISTANCE_MPC**2 / area_pc2
    def profile(image):
        return scale * np.array([image[(radius >= lo) & (radius < hi)].sum() for lo, hi in zip(inner, outer)])

    np.testing.assert_allclose(profile(flux), profiles[ROBUST], rtol=1e-10)
    smoothed = profile(matched)
    contrasts = {key: gas_contrast(angles, values) for key, values in (
        ("natural", profiles[NATURAL]), ("robust", profiles[ROBUST]), ("robust_at_natural_beam", smoothed))}
    return dict(input_sha256={k: meta[k]["sha256"] for k in (NATURAL, ROBUST)},
                archive_sha256={k: sha256(ARCHIVE / k) for k in ("ddo52_maps.json", "ddo52_rings.csv")},
                restoring_kernel_cov_east_north_arcsec2=covariance.tolist(),
                signed_robust_flux_before_after_jy_km_s=[float(flux.sum()), float(matched.sum())],
                radii_arcsec=angles.tolist(), primary_arcsec=list(PRIMARY),
                sigma_hi_msun_pc2=dict(natural=profiles[NATURAL].tolist(), robust=profiles[ROBUST].tolist(),
                                       robust_at_natural_beam=smoothed.tolist()),
                log_hi_contrast_dex=contrasts,
                robust_minus_natural_native_dex=contrasts["robust"] - contrasts["natural"],
                change_smoothing_robust_dex=contrasts["robust_at_natural_beam"] - contrasts["robust"],
                robust_minus_natural_common_beam_dex=contrasts["robust_at_natural_beam"] - contrasts["natural"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("map_directory", type=Path)
    parser.add_argument("output_json", type=Path)
    args = parser.parse_args()
    result = measure(args.map_directory)
    with args.output_json.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
