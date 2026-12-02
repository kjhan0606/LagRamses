#!/usr/bin/env python3
"""Measure DDO 154 moment-zero maps on fixed-geometry elliptical annuli."""

import argparse
import csv
import json
import math
from pathlib import Path
import re

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

MAPS = ("DDO154_NA_X0_P_R.FITS", "DDO154_R_X0_P_R.FITS")
CENTER = SkyCoord("12h54m06.2s", "+27d09m02s", frame="icrs")  # Iorio et al. Table 2
# Hunter et al. (2012), section 4.1; optically thin, hydrogen only.
HI_MASS_PER_FLUX = 235600.0  # Msun per (Mpc^2 Jy km/s)
LITTLE_THINGS_DISTANCE = 3.7  # Mpc; Hunter et al. and Iorio et al.
HUNTER_ROBUST_LOG_MAP_SUM = 6.35  # log10(Jy beam^-1 m/s), Table 4
HUNTER_ROBUST_MASS_PER_MAP_UNIT = 129.01  # Msun at 3.7 Mpc, Table 4
IORIO_HI_MASS = 25.1e7  # Msun at 3.7 Mpc, Table 1
CARIGNAN_PURTON_FLUX = 105.0  # Jy km/s, Table 1


def published_fluxes():
    mass_per_flux = HI_MASS_PER_FLUX * LITTLE_THINGS_DISTANCE ** 2
    return {
        "hunter_2012_robust_map": (
            10 ** HUNTER_ROBUST_LOG_MAP_SUM * HUNTER_ROBUST_MASS_PER_MAP_UNIT / mass_per_flux
        ),
        "iorio_2017_smoothed_natural_cube": IORIO_HI_MASS / mass_per_flux,
        "carignan_purton_1998_combined_drao_vla": CARIGNAN_PURTON_FLUX,
    }


def read_map(path):
    with fits.open(path) as hdul:
        hdul.verify("exception")
        header = hdul[0].header
        data = np.array(hdul[0].data.squeeze(), dtype=np.float64)
    if header["OBJECT"].strip() != "DDO154" or header["BUNIT"].strip() != "JY/B*M/S":
        raise ValueError(f"unexpected target or units: {path}")
    if data.shape != (1024, 1024) or not np.isfinite(data).all():
        raise ValueError(f"unexpected map shape or nonfinite pixels: {path}")
    history = "\n".join(header["HISTORY"])
    beam = re.search(r"AIPS +CLEAN BMAJ=\s*(\S+) BMIN=\s*(\S+) BPA=\s*(\S+)", history)
    if not beam or "REMAG  /PIXVAL =  0.000E+00" not in history:
        raise ValueError(f"missing beam or zero-blanking record: {path}")
    major_deg, minor_deg, _ = map(float, beam.groups())
    beam_arcsec2 = math.pi * (3600 ** 2) * major_deg * minor_deg / (4 * math.log(2))
    wcs = WCS(header).celestial
    pixel_arcsec2 = abs(np.linalg.det(wcs.pixel_scale_matrix)) * 3600 ** 2
    # The projected pixel area is treated as constant across the small image.
    y, x = np.indices(data.shape)
    sky_offset = wcs.pixel_to_world(x, y).transform_to(CENTER.skyoffset_frame())
    offsets = (sky_offset.lon.arcsec, sky_offset.lat.arcsec)
    return data, offsets, pixel_arcsec2, beam_arcsec2


def measure(data, offsets, pixel_area, beam_area, distance, inclination, pa):
    east, north = offsets
    pa = math.radians(pa)
    cos_i = math.cos(math.radians(inclination))
    major_axis = east * math.sin(pa) + north * math.cos(pa)
    minor_axis = (east * math.cos(pa) - north * math.sin(pa)) / cos_i
    radius = np.hypot(major_axis, minor_axis)
    pc_per_arcsec = 1e6 * distance / u.rad.to(u.arcsec)
    flux_per_map_unit = pixel_area / (1000 * beam_area)
    mass_per_map_unit = HI_MASS_PER_FLUX * distance ** 2 * flux_per_map_unit
    rows = []
    for inner in range(0, 420, 30):
        outer = inner + 30
        values = data[(radius >= inner) & (radius < outer)]
        area = math.pi * (outer ** 2 - inner ** 2)
        disk_area_pc2 = area * pc_per_arcsec ** 2
        expected_pixels = area * cos_i / pixel_area
        signed_mass = float(values.sum()) * mass_per_map_unit
        positive_mass = float(values[values > 0].sum()) * mass_per_map_unit
        rows.append({
            "r_inner_arcsec": inner, "r_outer_arcsec": outer,
            "r_outer_kpc": outer * pc_per_arcsec / 1000,
            "pixels": values.size, "map_area_over_annulus_area": values.size / expected_pixels,
            "zero_pixels": int(np.count_nonzero(values == 0)),
            "negative_pixels": int(np.count_nonzero(values < 0)),
            "hi_mass_signed_msun": signed_mass,
            "sigma_hi_signed_msun_pc2": signed_mass / disk_area_pc2,
            "sigma_hi_positive_clipped_msun_pc2": positive_mass / disk_area_pc2,
        })
    map_sum = float(data.sum())
    integrated_flux = map_sum * flux_per_map_unit
    summary = {
        "signed_map_sum_jy_beam_inv_m_s": map_sum,
        "total_signed_flux_jy_km_s": integrated_flux,
        "total_signed_hi_mass_msun": integrated_flux * HI_MASS_PER_FLUX * distance ** 2,
        "hi_mass_inside_420_arcsec_msun": sum(row["hi_mass_signed_msun"] for row in rows),
        "fractional_flux_difference_from_published": {
            key: integrated_flux / reference - 1 for key, reference in published_fluxes().items()
        },
    }
    return rows, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("map_dir", type=Path)
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()
    distance = 4.04
    pa = 226.1
    rows = []
    summaries = []
    for filename in MAPS:
        data, offsets, pixel_area, beam_area = read_map(args.map_dir / filename)
        for inclination in (64.0, 67.9):
            annuli, summary = measure(data, offsets, pixel_area, beam_area, distance, inclination, pa)
            settings = {"file": filename, "distance_mpc": distance, "inclination_deg": inclination, "pa_deg": pa}
            rows.extend(settings | row for row in annuli)
            summaries.append(settings | summary)

    args.out_dir.mkdir()
    with (args.out_dir / "annuli.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    report = {
        "scope": "fixed-geometry HI sensitivity analysis, without helium; no adopted mass model",
        "mask": "exported zeros include blanked pixels; the signed and positivity-clipped profiles are scenarios, not confidence bounds",
        "geometry": "SPARC distance and one inclination; Iorio et al. Table 2 center, PA and alternative inclination; no warp fit",
        "published_fluxes_jy_km_s": published_fluxes(),
        "published_flux_scope": "different weighting, masking and baseline coverage; comparisons are descriptive and do not rescale either map",
        "maps": summaries,
    }
    (args.out_dir / "summary.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
