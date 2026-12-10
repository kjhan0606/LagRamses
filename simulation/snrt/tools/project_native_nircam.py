#!/usr/bin/env python3
"""Project native stellar aperture spectra through STScI NIRCam responses.

Read the two-column Microns/Throughput photon response published by STScI.
The luminosity distance is explicit and must correspond to the input redshift.
Results are stellar-only reference apparent AB magnitudes and nJy.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import tempfile

import h5py
import numpy as np

from build_parsec_native_sed import digest
from synthesize_native_uv import C_ANGSTROM_S, PC_CM


def bandpass(path):
    with path.open() as stream:
        if stream.readline().lower().split() != ["microns", "throughput"]:
            raise ValueError(f"{path}: expected STScI Microns/Throughput header")
        curve = np.loadtxt(stream, ndmin=2)
    if (curve.shape[1] != 2 or len(curve) < 2 or not np.isfinite(curve).all()
            or np.any(curve[:, 0] <= 0) or np.any(np.diff(curve[:, 0]) <= 0)
            or np.any((curve[:, 1] < 0) | (curve[:, 1] > 1))):
        raise ValueError(f"{path}: invalid NIRCam response")
    positive = np.flatnonzero(curve[:, 1] > 0)
    if not len(positive):
        raise ValueError(f"{path}: empty filter throughput")
    first, last = max(positive[0]-1, 0), positive[-1]+2
    return curve[first:last, 0]*1e4, curve[first:last, 1]


def quadrature(knots):
    # Four Gauss-Legendre points per segment integrate the cubic numerator
    # exactly and resolve the smooth T/λ denominator on the same segments.
    halfstep = np.diff(knots)/2
    centers = knots[:-1]+halfstep
    x, weight = np.polynomial.legendre.leggauss(4)
    return ((centers[:, None]+halfstep[:, None]*x).ravel(),
            (halfstep[:, None]*weight).ravel())


def response_weights(wave, filter_wave, response, redshift):
    """Return measured passband support, coverage and linear-SED weights."""
    rest = filter_wave/(1+redshift)
    x, weight = quadrature(rest)
    denominator = np.sum(weight*np.interp(x, rest, response)/x)
    lo, hi = max(wave[0], rest[0]), min(wave[-1], rest[-1])
    if hi <= lo:
        return 0.0, None, rest[[0, -1]]
    knots = np.unique(np.r_[lo, hi, rest[(lo < rest) & (rest < hi)],
                            wave[(lo < wave) & (wave < hi)]])
    x, weight = quadrature(knots)
    weight *= np.interp(x, rest, response)
    coverage = min(1.0, float(np.sum(weight/x)/denominator))
    # A filter whose tabulated support runs into missing continuum receives no
    # apparent magnitude. A retained throughput fraction alone cannot bound
    # an unknown spectrum outside the supplied wavelength interval.
    if rest[0] < wave[0] or rest[-1] > wave[-1]:
        return coverage, None, rest[[0, -1]]
    upper = np.clip(np.searchsorted(wave, x, side="right"), 1, len(wave)-1)
    fraction = (x-wave[upper-1])/(wave[upper]-wave[upper-1])
    weight *= x/denominator
    coefficients = np.bincount(upper-1, weights=weight*(1-fraction), minlength=len(wave))
    coefficients += np.bincount(upper, weights=weight*fraction, minlength=len(wave))
    return coverage, coefficients, rest[[0, -1]]


def project(spectra, filters, redshift, distance):
    if not np.isfinite([redshift, distance]).all() or redshift < 0 or distance <= 0:
        raise ValueError("finite nonnegative redshift and positive luminosity distance are required")
    with h5py.File(spectra, "r") as source:
        schema = source.attrs["schema"]
        direct = schema == "lagramses_direct_dust_galaxy_uv_v1"
        if not direct and schema != "lagramses_intrinsic_galaxy_uv_v1":
            raise ValueError("unsupported stellar aperture spectrum")
        sightline = str(source.attrs["sightline"]) if direct else None
        snapshot = source.attrs["snapshot"]
        ids = source["galaxy_id"][...]
        wave = source["wavelength_angstrom"][...]
        luminosity = source["l_lambda_erg_s_angstrom"][...]
    if (ids.ndim != 1 or ids.dtype.kind not in "iu"
            or len(ids) == 0 or len(np.unique(ids)) != len(ids)
            or wave.ndim != 1 or len(wave) < 2 or np.any(wave <= 0) or np.any(np.diff(wave) <= 0)
            or luminosity.shape != (len(ids), len(wave)) or np.any(luminosity < 0)
            or not np.isfinite(wave).all() or not np.isfinite(luminosity).all()):
        raise ValueError("invalid intrinsic aperture wavelength grid or spectrum")
    rows = [{"aperture_id": int(identity), "bands": {}} for identity in ids]
    bands = {}
    # f_nu=(1+z) L_nu/(4πD_L²); the integral is on rest-frame wavelengths.
    flux_scale = (1+redshift)/(4*np.pi*(distance*1e6*PC_CM)**2*C_ANGSTROM_S)
    for name, path in filters.items():
        filter_wave, response = bandpass(path)
        coverage, coefficients, limits = response_weights(wave, filter_wave, response, redshift)
        bands[name] = dict(
            throughput_sha256=digest(path),
            covered_photon_response_fraction=coverage,
            filter_rest_support_angstrom=limits.tolist(),
            status="full_continuum_coverage" if coefficients is not None else "missing_continuum",
        )
        if coefficients is None:
            for row in rows:
                row["bands"][name] = None
            continue
        flux = (luminosity @ coefficients)*flux_scale
        if not np.isfinite(flux).all():
            raise ValueError(f"{name}: invalid projected flux")
        for row, value in zip(rows, flux):
            row["bands"][name] = dict(
                flux_njy=float(value*1e32),
                apparent_ab=float(-2.5*np.log10(value)-48.6) if value > 0 else None,
            )
    return dict(
        schema=("lagramses_direct_dust_nircam_reference_v1" if direct
                else "lagramses_intrinsic_nircam_reference_v1"),
        snapshot=snapshot,
        spectra_sha256=digest(spectra),
        redshift=redshift,
        luminosity_distance_mpc=distance,
        spectrum_rest_support_angstrom=wave[[0,-1]].tolist(),
        scope=("direct D03 stellar continuum including absorption and out-scattering along the measured ray; "
               "no scattered light entering the ray, gas, or IGM" if direct
               else "stellar continuum with no dust, gas, or IGM attenuation"),
        **({"sightline": sightline} if direct else {}),
        filters=bands,
        apertures=rows,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectra", type=Path, required=True)
    parser.add_argument("--redshift", type=float, required=True)
    parser.add_argument("--luminosity-distance-mpc", type=float, required=True)
    parser.add_argument("--filter", nargs=2, metavar=("BAND", "THROUGHPUT"), action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error(f"output already exists: {args.output}")
    filters = {name: Path(path) for name, path in args.filter}
    if len(filters) != len(args.filter):
        parser.error("duplicate filter names")
    result = project(args.spectra, filters, args.redshift, args.luminosity_distance_mpc)
    with tempfile.NamedTemporaryFile(mode="w", dir=args.output.parent, delete=False) as staging:
        try:
            json.dump(result, staging, indent=2, allow_nan=False)
            staging.write("\n")
            staging.flush()
            os.link(staging.name, args.output)
        finally:
            Path(staging.name).unlink(missing_ok=True)


if __name__ == "__main__":
    main()
