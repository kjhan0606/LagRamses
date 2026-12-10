#!/usr/bin/env python3
"""Sum intrinsic PARSEC UV spectra for explicitly supplied stellar memberships.

The input membership CSV has source_id and galaxy_id columns. IDs absent
from the membership are excluded. The measured galaxies/apertures inherit
the meaning of that file. This calculates stellar continuum at the snapshot
time. Optional native D03 columns provide the extinction of the direct beam
on one sightline. Gas, scattered-in light, and IGM are outside this model.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import tempfile

import h5py
import numpy as np

from build_parsec_native_sed import digest
from read_native_stellar_catalogue import SECONDS_PER_MYR


C_ANGSTROM_S = 2.99792458e18
PC_CM = 3.085677581491367e18


class NativeUV:
    """Piecewise-constant luminosities that reproduce the native age integrals."""

    def __init__(self, continuum: Path, weights: Path):
        with h5py.File(continuum, "r") as source:
            if source.attrs["schema"] != "lagramses_parsec_uv_interval_v1":
                raise ValueError("unsupported native UV schema")
            if source.attrs["source_escape_fraction"] != 1.0:
                raise ValueError("intrinsic UV requires the unattenuated native source continuum")
            self.history = source.attrs["source_nodes_sha256"]
            self.wave = source["wavelength_angstrom"][...]
            metals = source["metallicity"][...]
            masses = source["mass_msun"][...]
            self.offsets = source["interval_offsets"][...]
            self.ages = source["age_myr"][...]
            self.rates = source["delta_l_lambda_erg_per_angstrom"][...]
        native = np.loadtxt(weights, ndmin=2)
        n = len(metals)
        if (n == 0 or metals.shape != (n,) or masses.shape != (n,)
                or native.shape != (n, 3) or not np.isfinite(native).all()
                or not np.array_equal(native[:, 0], metals)
                or not np.array_equal(native[:, 1], masses)
                or np.any(metals < 0) or np.any(masses <= 0) or np.any(native[:, 2] < 0)
                or not np.array_equal(np.lexsort((masses, metals)), np.arange(n))
                or len(np.unique(native[:, :2], axis=0)) != n):
            raise ValueError("native weights must agree with every continuum mass/metallicity node")
        if (self.offsets.shape != (n+1,) or self.offsets.dtype.kind not in "iu"
                or self.offsets[0] != 0 or self.offsets[-1] != len(self.ages)
                or np.any(np.diff(self.offsets.astype(np.int64)) < 2)
                or self.wave.ndim != 1 or len(self.wave) < 3 or np.any(np.diff(self.wave) <= 0)
                or self.rates.shape != (len(self.ages), len(self.wave))
                or not np.isfinite(self.wave).all() or np.any(self.wave <= 0)
                or not np.isfinite(self.ages).all()
                or not np.isfinite(self.rates).all() or np.any(self.rates < 0)):
            raise ValueError("invalid native UV wavelength or interval arrays")
        self.metals, self.starts = np.unique(metals, return_index=True)
        self.starts = np.r_[self.starts, n]
        self.weights = native[:, 2]
        for lo, hi in zip(self.offsets[:-1], self.offsets[1:]):
            dt = np.diff(self.ages[lo:hi])
            if self.ages[lo] != 0 or np.any(dt <= 0) or np.any(self.rates[lo] != 0):
                raise ValueError("invalid native UV age zero or interval ordering")
            self.rates[lo+1:hi] /= dt[:, None] * SECONDS_PER_MYR

    def _metallicity_weights(self, metals):
        upper = np.searchsorted(self.metals, metals)
        lower = np.maximum(upper - 1, 0)
        upper = np.minimum(upper, len(self.metals) - 1)
        zl, zu = self.metals[lower], self.metals[upper]
        # Use the same exact-node tolerance and linear mass-fraction mix as M5.
        eps = np.finfo(float).eps * 32
        exact_lower = np.abs(metals-zl) <= eps*np.maximum(np.abs(metals), zl)
        exact_upper = np.abs(metals-zu) <= eps*np.maximum(np.abs(metals), zu)
        if np.any(((metals < zl) | (metals > zu)) & ~(exact_lower | exact_upper)):
            raise ValueError("stellar birth metallicity outside bound native UV grid")
        lower = np.where(exact_upper, upper, lower)
        upper = np.where(exact_lower, lower, upper)
        fraction = np.divide(
            metals-zl, zu-zl, out=np.zeros_like(metals), where=lower != upper,
        )
        return lower, upper, fraction

    def luminosity(self, ages, metals):
        """Return L_lambda per formed Msun, using the right interval at knots."""
        ages, metals = np.asarray(ages, dtype=float), np.asarray(metals, dtype=float)
        if (ages.ndim != 1 or ages.shape != metals.shape
                or not np.isfinite(ages).all() or not np.isfinite(metals).all()
                or np.any(ages < 0) or np.any(metals < 0)):
            raise ValueError("invalid stellar ages or birth metallicities")
        lower, upper, fraction = self._metallicity_weights(metals)
        result = np.zeros((len(ages), len(self.wave)))
        for z, (first, last) in enumerate(zip(self.starts[:-1], self.starts[1:])):
            mixture = np.where(lower == z, 1-fraction, 0) + np.where(upper == z, fraction, 0)
            selected = np.flatnonzero(mixture > 0)
            if not selected.size:
                continue
            age = ages[selected]
            for node in range(first, last):
                if self.weights[node] == 0:
                    continue
                lo, hi = self.offsets[node:node+2]
                # Each interval is stored on its upper edge. Ages beyond the
                # last edge have zero output, as in the Fortran age integral.
                row = np.searchsorted(self.ages[lo:hi], age, side="right") + lo
                live = row < hi
                result[selected[live]] += (
                    self.rates[row[live]] * (self.weights[node] * mixture[selected[live], None])
                )
        return result


def uv_diagnostics(wave, l_lambda):
    """Return AB M1500 and continuum log slope over tabulated 1300–2500 Angstrom."""
    band = (wave >= 1300) & (wave <= 2500)
    if wave[0] > 1300 or wave[-1] < 2500 or np.count_nonzero(band) < 3:
        raise ValueError("UV diagnostics require a grid covering 1300–2500 Angstrom")
    upper = np.searchsorted(wave, 1500)
    fraction = (1500 - wave[upper-1]) / (wave[upper] - wave[upper-1])
    lnu = (l_lambda[:, upper-1]*(1-fraction) + l_lambda[:, upper]*fraction) * 1500**2/C_ANGSTROM_S
    mag = np.full(len(lnu), np.nan)
    luminous = lnu > 0
    mag[luminous] = -2.5*np.log10(lnu[luminous]/(4*np.pi*(10*PC_CM)**2))-48.6
    beta = np.full(len(lnu), np.nan)
    valid = np.all(l_lambda[:, band] > 0, axis=1)
    log_wave = np.log(wave[band])
    centered = log_wave-log_wave.mean()
    beta[valid] = np.log(l_lambda[valid][:, band]) @ centered / (centered @ centered)
    return lnu, mag, beta


def catalogue_members(catalogue: Path, membership: Path):
    manifest = json.loads(catalogue.read_text())
    if (manifest["record_type"] != "native_ramses_stellar_catalogue"
            or manifest["schema_version"] != 1):
        raise ValueError("unsupported stellar catalogue")
    csv_path = Path(manifest["catalogue_csv"])
    if digest(csv_path) != manifest["catalogue_csv_sha256"]:
        raise ValueError("stellar catalogue checksum mismatch")
    columns = ("source_id", "initial_mass_msun", "age_myr", "birth_metallicity_mass_fraction")
    with csv_path.open(newline="") as stream:
        stars = np.fromiter(
            ((int(row[columns[0]]), *(float(row[name]) for name in columns[1:]))
             for row in csv.DictReader(stream)),
            dtype=[(columns[0], "i8"), *((name, "f8") for name in columns[1:])],
        )
    ids = stars["source_id"]
    if (len(stars) != manifest["star_count"]
            or np.any(ids <= 0) or np.any(ids[1:] <= ids[:-1])):
        raise ValueError("stellar catalogue requires unique, sorted source IDs and matching count")
    with membership.open(newline="") as stream:
        pairs = np.fromiter(
            ((int(row["source_id"]), int(row["galaxy_id"])) for row in csv.DictReader(stream)),
            dtype=np.dtype(("i8", 2)),
        )
    if not len(pairs) or np.any(pairs[:, 1] < 0):
        raise ValueError("membership must supply one or more non-negative galaxy IDs")
    if len(np.unique(pairs[:, 0])) != len(pairs):
        raise ValueError("a stellar source may belong to only one galaxy in this membership")
    rows = np.searchsorted(ids, pairs[:, 0])
    if np.any(rows == len(ids)) or np.any(ids[rows] != pairs[:, 0]):
        raise ValueError("membership contains source IDs missing from the stellar catalogue")
    selected = stars[rows]
    if np.any(selected["initial_mass_msun"] <= 0) or not np.isfinite(selected["initial_mass_msun"]).all():
        raise ValueError("initial stellar mass must be finite and positive")
    return selected, pairs[:, 1], manifest


def direct_dust_screen(columns_path, dielectric_directory, sightline, stars, manifest, wave):
    """Bind native dust columns to the same stars and evaluate the direct-beam opacity."""
    from build_d03_grain_optics import HC, grain_efficiencies, read_index
    from read_native_stellar_dust_columns import DUST_BINS

    columns = json.loads(columns_path.read_text())
    checkpoint = Path(manifest["checkpoint"]).resolve()
    if (Path(columns["checkpoint"]).resolve() != checkpoint
            or not np.isclose(columns["aexp"], manifest["scale_factor"], rtol=1e-12, atol=0)):
        raise ValueError("dust columns and stellar catalogue must refer to the same checkpoint")

    axis, sign = sightline[0], -1 if sightline[1] == "-" else 1
    by_star = {}
    for ray in columns["rays"]:
        if (ray["axis"], ray["sign"]) != (axis, sign):
            continue
        source = int(ray["star_id"])
        if source in by_star:
            raise ValueError(f"duplicate {sightline} dust ray for source {source}")
        by_star[source] = [ray["mass_column_g_cm2"][name] for name in DUST_BINS]
    missing = set(stars["source_id"]) - by_star.keys()
    if missing:
        raise ValueError(f"missing {sightline} dust ray for stellar source {min(missing)}")
    mass_column = np.array([by_star[source] for source in stars["source_id"]])
    if not np.isfinite(mass_column).all() or np.any(mass_column < 0):
        raise ValueError("dust columns must be finite and non-negative")

    identity_path = Path(__file__).resolve().parents[1]/"data/dust_d03_optics_generation_v1.json"
    identity = json.loads(identity_path.read_text())
    radii = np.asarray(identity["radii_cm"])
    densities = np.asarray(identity["solid_density_g_cm3"])
    with h5py.File(checkpoint, "r") as handle:
        optics = np.asarray(handle["header"].attrs["dust_optics_d03"]).ravel()
    if not np.array_equal(optics[:5], np.r_[2., radii, densities]):
        raise ValueError("checkpoint does not use the bound four-bin D03 grain model")

    tables = {}
    for source in identity["sources"]:
        name = source["url"].rsplit("/", 1)[1]
        path = dielectric_directory/name
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != source["sha256"]:
            raise ValueError(f"D03 input checksum mismatch for {name}")
        tables[name] = read_index(raw, name)
    qabs, qsca, _ = grain_efficiencies(tables, HC/(wave*1e-4))
    area_per_mass = .75/(np.repeat(densities, 2)*np.tile(radii, 2))
    opacity = (qabs + qsca)*area_per_mass[None, :]
    metadata = dict(sightline=sightline, dust_columns_sha256=digest(columns_path),
                    d03_identity_manifest_sha256=digest(identity_path),
                    path_proper_kpc=columns["path_proper_kpc"])
    return mass_column, opacity, metadata


def synthesize(continuum, weights, weights_sha256, catalogue, membership, output,
               dust_columns=None, dielectric_directory=None, sightline=None):
    if digest(weights) != weights_sha256:
        raise ValueError("native IMF weights checksum mismatch")
    stars, assignment, manifest = catalogue_members(catalogue, membership)
    model = NativeUV(continuum, weights)
    screen_inputs = (dust_columns, dielectric_directory, sightline)
    if any(value is not None for value in screen_inputs):
        if not all(value is not None for value in screen_inputs):
            raise ValueError("dust columns, dielectric directory and sightline are required together")
        mass_column, opacity, screen_metadata = direct_dust_screen(
            dust_columns, dielectric_directory, sightline, stars, manifest, model.wave,
        )
    else:
        screen_metadata = {}
    ids, inverse, count = np.unique(assignment, return_inverse=True, return_counts=True)
    spectrum = np.zeros((len(ids), len(model.wave)))
    masses = stars["initial_mass_msun"]
    for start in range(0, len(stars), 4096):
        part = slice(start, start+4096)
        per_mass = model.luminosity(stars["age_myr"][part], stars["birth_metallicity_mass_fraction"][part])
        luminosity = per_mass*masses[part, None]
        if screen_metadata:
            luminosity *= np.exp(-(mass_column[part] @ opacity.T))
        np.add.at(spectrum, inverse[part], luminosity)
    if not np.isfinite(spectrum).all():
        raise ValueError("stellar continuum overflow")
    lnu, magnitude, beta = uv_diagnostics(model.wave, spectrum)

    staging = tempfile.NamedTemporaryFile(dir=output.parent, prefix=f".{output.name}.", delete=False)
    staging.close()
    try:
        with h5py.File(staging.name, "w") as handle:
            handle.attrs.update(
                schema=("lagramses_direct_dust_galaxy_uv_v1" if screen_metadata
                        else "lagramses_intrinsic_galaxy_uv_v1"),
                source_nodes_sha256=model.history,
                continuum_sha256=digest(continuum),
                native_imf_weights_sha256=weights_sha256,
                stellar_catalogue_sha256=manifest["catalogue_csv_sha256"],
                membership_sha256=digest(membership),
                snapshot=manifest.get("checkpoint", manifest["output_dir"]),
                catalogue_star_count=manifest["star_count"],
                interpretation=("direct stellar beam with D03 absorption and out-scattering"
                                if screen_metadata else "intrinsic stellar reference with the supplied membership"),
                beta_convention="unweighted log(lambda)-log(L_lambda) fit at samples from 1300 to 2500 Angstrom",
            )
            handle.attrs.update(screen_metadata)
            handle["galaxy_id"], handle["member_count"] = ids, count
            handle["initial_stellar_mass_msun"] = np.bincount(inverse, weights=masses, minlength=len(ids))
            handle["wavelength_angstrom"] = model.wave
            handle["l_lambda_erg_s_angstrom"] = spectrum
            handle["l_nu_1500_erg_s_hz"] = lnu
            if screen_metadata:
                handle["m_1500_direct_ab"] = magnitude
                handle["uv_beta_direct"] = beta
            else:
                handle["m_1500_intrinsic_ab"] = magnitude
                handle["uv_beta_intrinsic"] = beta
        os.link(staging.name, output)
    finally:
        Path(staging.name).unlink(missing_ok=True)
    return {"assigned_star_count": len(stars), "snapshot_star_count": manifest["star_count"],
            "galaxy_count": len(ids), "finite_uv_diagnostics": int(np.isfinite(magnitude + beta).sum())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("continuum", "weights", "catalogue", "membership", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--weights-sha256", required=True)
    parser.add_argument("--dust-columns", type=Path)
    parser.add_argument("--dielectric-directory", type=Path)
    parser.add_argument("--sightline", choices=[axis+sign for axis in "xyz" for sign in "-+"])
    args = parser.parse_args()
    if args.output.exists():
        parser.error(f"output already exists: {args.output}")
    print(json.dumps(synthesize(**vars(args)), sort_keys=True))


if __name__ == "__main__":
    main()
