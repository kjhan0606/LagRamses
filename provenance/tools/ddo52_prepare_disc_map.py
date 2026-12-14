"""Prepare two fixed DDO 52 gravity sources from masked LITTLE THINGS H I and S4G light."""

import argparse
import csv
import gzip
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from ddo52_baryon_inputs import CENTER, DISTANCE_MPC, INC, PA, disc_plane_arcsec
from ddo154_hi_annuli import HI_MASS_PER_FLUX
from ddo154_hi_force import HELIUM_FACTOR
from ddo154_prepare_fixed_source import BOX_KPC, SURFACE_DENSITY_TO_CODE, UNIT_DENSITY, UNIT_LENGTH_CM
from sparc_feature_power import sha256


RESULTS = Path(__file__).resolve().parents[1] / "results"
STARS = RESULTS / "ddo52_stellar_source_20261203"
MAPS = RESULTS / "rar_feature_sample_20261203/ddo52_maps.json"
N = 256
STEP = 0.125  # kpc
ML = 0.5
KPC_PER_ARCSEC = DISTANCE_MPC * 1000 * np.deg2rad(1 / 3600)
# Oh et al. 2015, Table 1. The geometry is a sensitivity case for the same H I data.
OH2015_CENTER = SkyCoord("08h28m28.4s", "+41d51m26.5s")
OH2015_INC = np.deg2rad(43.)
OH2015_PA = np.deg2rad(8.2)


def stellar_pixels():
    """Integrate each annular luminosity on the map and retain the published continuation."""
    shells = np.genfromtxt(STARS / "stellar_annuli.csv", delimiter=",", names=True)
    meta = json.loads((STARS / "summary.json").read_text())
    edges = shells["outer_kpc"]
    np.testing.assert_allclose(shells["inner_kpc"], np.r_[0, edges[:-1]], atol=0, rtol=0)
    luminosity = shells["source_shell_Lsun"]
    tail = meta["model_luminosity_beyond_last_shell_Lsun"]
    h = meta["outer_h_kpc"]
    sub = 8
    coords = (np.arange(N*sub) + .5 - N*sub/2) * STEP/sub
    radius = np.hypot(coords[:, None], coords[None, :])
    shell = np.searchsorted(edges, radius, side="right")
    counts = np.bincount(shell.ravel())[:-1]
    if np.any(counts == 0) or np.any(luminosity < 0):
        raise ValueError("Stellar shell undersampling or negative light")
    light = np.r_[luminosity/counts, 0][shell]
    stop = N * STEP/2
    omitted = tail * np.exp(-(stop-edges[-1])/h) * (stop+h)/(edges[-1]+h)
    outer = (shell == len(edges)) & (radius < stop)
    weights = np.exp(-(radius[outer]-edges[-1])/h)
    light[outer] = (tail-omitted) * weights/weights.sum()
    mass = ML * light.reshape(N, sub, N, sub).sum(axis=(1, 3))
    total = meta["flux_mJy"]["measured_inner_plus_outer_exponential"] * meta["luminosity_Lsun_per_mJy"]
    np.testing.assert_allclose(mass.sum() + ML * omitted, ML * total, rtol=1e-12)
    return mass, dict(mass_msun=mass.sum(), mass_to_light=ML, truncation_radius_kpc=stop,
                      truncated_mass_msun=ML*omitted, annular_subpixels_per_axis=sub,
                      input_sha256={p: sha256(STARS / p) for p in ["summary.json", "stellar_annuli.csv"]})


def structure(x, y, mass):
    radius = np.hypot(x, y)
    phi = np.arctan2(y, x)
    last = 108 * KPC_PER_ARCSEC
    return dict(fraction_outside_last_ring=mass[radius > last].sum()/mass.sum(),
                harmonic_amplitudes=[abs(np.sum(mass*np.exp(1j*m*phi)))/mass.sum() for m in (1, 2)])


def annular_structure(x, y, mass, reduction, stage, edges):
    radius = np.hypot(x, y)
    phi = np.arctan2(y, x)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        inside = (radius >= lo) & (radius < hi)
        weights = mass[inside]
        total = weights.sum()
        if total <= 0:
            raise ValueError("Nonpositive annular H I mass")
        row = dict(reduction=reduction, stage=stage, inner_kpc=lo, outer_kpc=hi, hi_mass_msun=total)
        for m in (1, 2):
            moment = np.sum(weights*np.exp(1j*m*phi[inside])) / total
            row[f"m{m}_cos"] = moment.real
            row[f"m{m}_sin"] = moment.imag
        rows.append(row)
    np.testing.assert_allclose(sum(r["hi_mass_msun"] for r in rows), mass.sum(), rtol=1e-12)
    return rows


def gas_pixels(path, meta, reduction, edges, *, center=CENTER, inclination=INC, position_angle=PA):
    if sha256(path) != meta["sha256"]:
        raise ValueError(f"Unexpected H I file checksum for {path}")
    with fits.open(path) as hdu:
        header = hdu[0].header
        image = np.asarray(hdu[0].data.squeeze(), dtype=float)
        wcs = WCS(header).celestial
    if header["BUNIT"].strip() != "JY/B*M/S" or not np.isfinite(image).all():
        raise ValueError(f"Unexpected H I units or pixel mask in {path}")
    row, col = np.nonzero(image)
    x, y = disc_plane_arcsec(
        wcs, col, row, center=center, inclination=inclination, position_angle=position_angle
    )
    x, y = x*KPC_PER_ARCSEC, y*KPC_PER_ARCSEC
    pixel_area = abs(np.linalg.det(wcs.pixel_scale_matrix)) * 3600**2
    beam_area = np.pi * np.prod(meta["beam_arcsec"])/(4*np.log(2))
    mass = image[row, col] * (pixel_area/beam_area/1000 * HI_MASS_PER_FLUX * DISTANCE_MPC**2)
    total = mass.sum()
    np.testing.assert_allclose(total, meta["signed_hi_mass_msun"], rtol=1e-12)
    # Deposit mass into the disc plane, with no multiplicative inclination correction.
    ix, iy = x/STEP + N/2 - .5, y/STEP + N/2 - .5
    i, j = np.floor(ix).astype(int), np.floor(iy).astype(int)
    if min(i.min(), j.min()) < 0 or max(i.max(), j.max())+1 >= N:
        raise ValueError("Nonzero native H I extends beyond the target map")
    fx, fy = ix-i, iy-j
    pixels = np.zeros((N, N))
    for di, wx in enumerate((1-fx, fx)):
        for dj, wy in enumerate((1-fy, fy)):
            np.add.at(pixels, (j+dj, i+di), mass*wx*wy)
    coords = (np.arange(N) + .5 - N/2)*STEP
    gx, gy = np.meshgrid(coords, coords)
    np.testing.assert_allclose([pixels.sum(), (pixels*gx).sum(), (pixels*gy).sum()],
                               [total, mass@x, mass@y], rtol=1e-12, atol=1e-6)
    clipped = -pixels[pixels < 0].sum()
    pixels = np.maximum(pixels, 0)
    scale = total/pixels.sum()
    pixels *= scale
    rings = annular_structure(x, y, mass, reduction, "native", edges)
    rings.extend(annular_structure(gx, gy, pixels, reduction, "prepared", edges))
    return pixels * HELIUM_FACTOR, rings, dict(
        file=path.name, sha256=meta["sha256"], signed_hi_mass_msun=total,
        gas_mass_with_helium_msun=total * HELIUM_FACTOR, native=structure(x, y, mass),
        prepared=structure(gx, gy, pixels), largest_native_radius_kpc=np.hypot(x, y).max(),
        negative_mass_removed_after_deposition_msun=clipped, hi_renormalization=scale)


def write_map(path, stars, gas, *, size=N, pitch=STEP):
    if not 0 < pitch*size <= BOX_KPC or any(a.shape != (size,size) for a in (stars,gas)):
        raise ValueError("Invalid disc map extent or shape")
    to_code = SURFACE_DENSITY_TO_CODE / (pitch*1000)**2
    if not all(np.isfinite(a).all() and a.min() >= 0 for a in (stars, gas)):
        raise ValueError("Invalid surface mass")
    with path.open("xb") as raw, gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="ascii", newline="\n") as out:
            out.write(f"LAGRAMSES_DISC_MAP_V1\n{size} {pitch/BOX_KPC:.17e}\n")
            np.savetxt(out, to_code*np.column_stack([stars.ravel(), gas.ravel()]), fmt="%.17e")
    with gzip.open(path, "rt") as inp:
        if inp.readline().strip() != "LAGRAMSES_DISC_MAP_V1":
            raise ValueError("Map version mismatch")
        n, step = inp.readline().split()
        if int(n) != size or float(step) != pitch/BOX_KPC:
            raise ValueError("Map geometry mismatch")
        recovered = np.loadtxt(inp).reshape(size, size, 2)/to_code
    np.testing.assert_allclose(recovered, np.stack([stars, gas], axis=-1), rtol=3e-16)
    return sha256(path)


def prepare(radio_directory, output_directory, *, center=CENTER, inclination=INC, position_angle=PA):
    stars, stellar_summary = stellar_pixels()
    summary = dict(stars=stellar_summary, gas={}, geometry=dict(
        centre_deg=[center.ra.deg, center.dec.deg], distance_mpc=DISTANCE_MPC,
        inclination_deg=np.rad2deg(inclination), pa_deg=np.rad2deg(position_angle), last_ring_kpc=108*KPC_PER_ARCSEC),
        source=dict(box_kpc=BOX_KPC, pixels_per_axis=N, step_kpc=STEP, gravity_type=-6,
                    helium_factor=HELIUM_FACTOR, unit_length_cm=UNIT_LENGTH_CM,
                    unit_density_g_cm3=UNIT_DENSITY, exponential_heights_kpc=[0.196 * 1.53**.633, .2]))
    # Use the published ring binning shared by the stellar and H I preparations.
    shells = np.genfromtxt(STARS / "stellar_annuli.csv", delimiter=",", names=True)
    edges = np.r_[0, shells["outer_kpc"], N * STEP/2]
    rings = []
    for meta in json.loads(MAPS.read_text()):
        if meta["unit"] != "JY/B*M/S":
            continue
        path = radio_directory / meta["file"]
        name = {"DDO52_NA_X0_P_R.FITS": "natural", "DDO52_R_X0_P_R.FITS": "robust"}[path.name]
        gas, rows, info = gas_pixels(
            path, meta, name, edges, center=center, inclination=inclination, position_angle=position_angle
        )
        rings.extend(rows)
        info["packed_map_sha256"] = write_map(output_directory / f"{name}_disc_map_code.dat.gz", stars, gas)
        summary["gas"][name] = info
    if set(summary["gas"]) != {"natural", "robust"}:
        raise ValueError("Expected both H I reductions")
    with (output_directory / "hi_structure.csv").open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rings[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rings)
    with (output_directory / "sources.json").open("x") as out:
        json.dump(summary, out, indent=2, allow_nan=False)
        out.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("radio_directory", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    out = args.output_directory
    if out.exists():
        raise FileExistsError(f"Use a new output directory: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as scratch:
        stage = Path(scratch) / "maps"
        stage.mkdir()
        prepare(args.radio_directory, stage)
        stage.rename(out)


if __name__ == "__main__":
    main()
