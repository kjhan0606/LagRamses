"""Measure masked MHONGOOSE H I flux and annular profiles for ESO 444-G084 or NGC 1744."""

import argparse
import csv
from hashlib import file_digest
import json
from pathlib import Path

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from ddo154_hi_annuli import HI_MASS_PER_FLUX


DISTANCE_MPC = 4.60
PC_PER_ARCSEC = 1e6 * DISTANCE_MPC / u.rad.to(u.arcsec)
CONFIGS = ("r00_t00", "r10_t00")
GEOMETRIES = {
    "Namumba2025": (("13h37m19.8s", "-28d02m46.4s"), 49, 90),
    "Veronese2026": (("13h37m21.57s", "-28d03m03.0s"), 47, 70),
}
FEATURE_RADII_KPC = np.array([1.29, 2.32, 4.44]) * DISTANCE_MPC / 4.83
EDGES_ARCSEC = np.arange(0, 331, 15)


def read_image(path):
    with fits.open(path) as images:
        images.verify("exception")
        header = images[0].header
        image = np.array(images[0].data.squeeze())
    if image.ndim != 2:
        raise ValueError(f"Expected a two-dimensional image in {path}")
    return image, header


def load_maps(directory, config, *, distance_mpc=DISTANCE_MPC, source_label=None):
    paths = [directory / f"{config}_{suffix}.fits" for suffix in ("mom0_pb", "mask-2d", "primbeam")]
    intensity, header = read_image(paths[0])
    mask, mask_header = read_image(paths[1])
    beam, beam_header = read_image(paths[2])
    wcs = WCS(header).celestial
    if header["BUNIT"].strip() != "Jy/beam*m/s":
        raise ValueError(f"Unexpected moment-zero unit in {paths[0]}")
    if any(image.shape != intensity.shape for image in (mask, beam)) or not all(
        wcs.wcs.compare(WCS(other).celestial.wcs) for other in (mask_header, beam_header)
    ):
        raise ValueError(f"Images have inconsistent sky grids for {config}")
    finite = np.isfinite(intensity)
    if source_label is None and not np.all((mask == 0) | (mask == 1)):
        raise ValueError(f"Nonbinary projected source mask for {config}")
    if source_label is not None and (not np.isfinite(mask).all() or np.any(mask < 0)
                                     or not np.all(mask == np.floor(mask))):
        raise ValueError(f"Invalid labelled source mask for {config}")
    detected = mask > 0
    if source_label is not None:
        detected &= finite
    if not np.array_equal(detected, finite & (intensity != 0)):
        raise ValueError(f"Projected mask and detected moment-zero pixels differ for {config}")
    footprint = (mask == (1 if source_label is None else source_label)) & finite
    if not np.any(footprint):
        raise ValueError(f"Source is absent from the primary-beam-corrected map for {config}")
    if not np.array_equal(finite, np.isfinite(beam)) or not np.all((beam[footprint] > 0) & (beam[footprint] <= 1)):
        raise ValueError(f"Invalid primary beam in the retained source footprint for {config}")
    y, x = np.nonzero(footprint)
    pixels_arcsec2 = abs(np.linalg.det(wcs.pixel_scale_matrix)) * 3600**2
    beam_arcsec2 = np.pi * header["BMAJ"] * header["BMIN"] * 3600**2 / (4 * np.log(2))
    flux = intensity[footprint].astype(np.float64) * pixels_arcsec2 / (1000 * beam_arcsec2)
    metadata = {
        "configuration": config,
        "shape": list(intensity.shape),
        "pixel_area_arcsec2": pixels_arcsec2,
        "restoring_beam_arcsec": [header["BMAJ"] * 3600, header["BMIN"] * 3600],
        "restoring_beam_pa_deg": header["BPA"],
        "pixels_in_source_mask": len(flux),
        "negative_intensity_pixels": int(np.count_nonzero(flux < 0)),
        "primary_beam_min_in_source_mask": float(np.min(beam[footprint])),
        "total_signed_flux_jy_km_s": float(flux.sum()),
        "total_positive_clipped_flux_jy_km_s": float(np.maximum(flux, 0).sum()),
        "total_detected_hi_mass_msun": float(flux.sum() * HI_MASS_PER_FLUX * distance_mpc**2),
    }
    if source_label is not None:
        metadata["source_mask_label"] = source_label
        metadata["other_detected_pixels"] = int(np.count_nonzero(detected & ~footprint))
    return wcs.pixel_to_world(x, y), flux, metadata



def annuli(sky, flux, geometry, pixel_area, *, distance_mpc=DISTANCE_MPC,
           edges_arcsec=EDGES_ARCSEC, feature_radii_kpc=FEATURE_RADII_KPC):
    pc_per_arcsec = 1e6 * distance_mpc / u.rad.to(u.arcsec)
    coordinates, inclination_deg, pa_deg = geometry
    center = SkyCoord(*coordinates, frame="icrs")
    projected = sky.transform_to(center.skyoffset_frame())
    east, north = projected.lon.arcsec, projected.lat.arcsec
    pa = np.deg2rad(pa_deg)
    cos_i = np.cos(np.deg2rad(inclination_deg))
    major = east * np.sin(pa) + north * np.cos(pa)
    minor = (east * np.cos(pa) - north * np.sin(pa)) / cos_i
    radius = np.hypot(major, minor)
    counts, _ = np.histogram(radius, bins=edges_arcsec)
    det_flux, _ = np.histogram(radius, bins=edges_arcsec, weights=flux)
    clipped_flux, _ = np.histogram(radius, bins=edges_arcsec, weights=np.maximum(flux, 0))
    area = np.pi * np.diff(edges_arcsec**2)
    scale = HI_MASS_PER_FLUX * distance_mpc**2
    rows = []
    for i, count in enumerate(counts):
        inner, outer = edges_arcsec[i:i + 2]
        mass = det_flux[i] * scale
        disk_area = area[i] * pc_per_arcsec**2
        rows.append({
            "r_inner_arcsec": inner,
            "r_outer_arcsec": outer,
            "r_outer_kpc": outer * pc_per_arcsec / 1000,
            "pixels_in_source_mask": count,
            "projected_source_mask_area_fraction": count * pixel_area / (area[i] * cos_i),
            "detected_hi_mass_msun": mass,
            "detected_sigma_hi_msun_pc2": mass / disk_area,
            "positive_clipped_sigma_hi_msun_pc2": clipped_flux[i] * scale / disk_area,
        })
    inside = [float(flux[radius < r * 1000 / pc_per_arcsec].sum() * scale) for r in feature_radii_kpc]
    return rows, {
        "geometry_center_icrs": center.to_string("hmsdms", precision=2),
        "geometry_inclination_deg": inclination_deg,
        "geometry_pa_deg": pa_deg,
        "feature_enclosed_detected_hi_mass_msun": inside,
        "profile_outer_enclosed_detected_hi_mass_msun": float(det_flux.sum() * scale),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("map_directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--target", choices=("eso444", "ngc1744"), default="eso444")
    args = parser.parse_args()
    distance, edges, geometries, feature_radii = DISTANCE_MPC, EDGES_ARCSEC, GEOMETRIES, FEATURE_RADII_KPC
    if args.target == "ngc1744":
        distance = 9.3
        # 16 arcsec is just above the major FWHM of the fine beam in the disc plane.
        edges = np.arange(0, 641, 16)
        geometries = {"Veronese2026": (("04h59m58.84s", "-26d01m34.0s"), 62, 162)}
        feature_radii = np.array([])
    rows, measurements = [], []
    for config in CONFIGS:
        sky, flux, metadata = load_maps(args.map_directory, config, distance_mpc=distance,
                                        source_label=1 if args.target == "ngc1744" else None)
        cases = {}
        for name, geometry in geometries.items():
            profile, cases[name] = annuli(sky, flux, geometry, metadata["pixel_area_arcsec2"],
                                         distance_mpc=distance, edges_arcsec=edges,
                                         feature_radii_kpc=feature_radii)
            rows.extend({"configuration": config, "geometry": name} | row for row in profile)
        measurements.append(metadata | {"fixed_geometry_measurements": cases})
    inputs = {}
    for config in CONFIGS:
        for suffix in ("mom0_pb", "mask-2d", "primbeam"):
            name = f"{config}_{suffix}.fits"
            with (args.map_directory / name).open("rb") as stream:
                inputs[name] = file_digest(stream, "sha256").hexdigest()
    report = {
        "scope": ("Hydrogen alone, detected flux at two resolutions with two fixed-geometry reductions"
                  if args.target == "eso444" else "Hydrogen alone, detected flux at two resolutions with fixed geometry"),
        "distance_mpc": distance,
        "feature_radii_kpc": feature_radii.tolist(),
        "profile_outer_edge_kpc": edges[-1] * (1e6 * distance / u.rad.to(u.arcsec)) / 1000,
        "inputs_sha256": inputs,
        "maps": measurements,
    }
    args.output.mkdir()
    with (args.output / "annuli.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (args.output / "summary.json").open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
