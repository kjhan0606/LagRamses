"""Measure DDO 52 baryonic map coverage on the published tilted-ring grid."""

import argparse
import csv
import io
import json
import re
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from ddo154_hi_annuli import HI_MASS_PER_FLUX
from sparc_feature_power import sha256


# Iorio et al. Table 2. This calculation uses a single orientation for all radii.
CENTER = SkyCoord("08h28m28.5s", "+41d51m21s")
INC = np.deg2rad(55.1)
PA = np.deg2rad(6.5)
DISTANCE_MPC = 10.3


def disc_plane_arcsec(wcs, x, y, *, center=CENTER, inclination=INC, position_angle=PA):
    offsets = wcs.pixel_to_world(x, y).transform_to(center.skyoffset_frame())
    east, north = offsets.lon.arcsec, offsets.lat.arcsec
    return (east * np.sin(position_angle) + north * np.cos(position_angle),
            (east * np.cos(position_angle) - north * np.sin(position_angle)) / np.cos(inclination))


def measure(path, radii, edges, *, center=CENTER, inclination=INC,
            position_angle=PA, distance_mpc=DISTANCE_MPC, radio_object="DDO52"):
    with fits.open(path) as hdul:
        hdul.verify("exception")
        h = hdul[0].header
        image = np.asarray(hdul[0].data.squeeze(), dtype=float)
    wcs = WCS(h).celestial
    y, x = np.indices(image.shape)
    major, minor = disc_plane_arcsec(
        wcs, x, y, center=center, inclination=inclination, position_angle=position_angle
    )
    radius = np.hypot(major, minor)
    pixel_area = abs(np.linalg.det(wcs.pixel_scale_matrix)) * 3600**2
    meta = {"file": path.name, "sha256": sha256(path), "shape": list(image.shape),
            "pixel_area_arcsec2": float(pixel_area), "unit": h["BUNIT"]}
    radio = path.suffix == ".FITS"
    if radio:
        if h["OBJECT"].strip() != radio_object or h["BUNIT"].strip() != "JY/B*M/S":
            raise ValueError(f"Unexpected radio input {path}")
        beam, = [line for line in h["HISTORY"] if "CLEAN BMAJ" in line]
        major_deg, minor_deg, beam_pa = map(float, re.findall(r"(?:BMAJ|BMIN|BPA)=\s*([-+.E0-9]+)", beam))
        beam_axes = np.array([major_deg, minor_deg]) * 3600
        beam_area = np.pi * np.prod(beam_axes) / (4 * np.log(2))
        scale = pixel_area / (1000 * beam_area)
        total_flux = np.nansum(image) * scale
        meta.update(beam_arcsec=beam_axes.tolist(), beam_pa_deg=beam_pa,
                    signed_flux_jy_km_s=float(total_flux),
                    signed_hi_mass_msun=float(total_flux * HI_MASS_PER_FLUX * distance_mpc**2))
    elif h["BUNIT"].strip() != "MJy/sr" or h["INSTRUME"].strip() != "IRAC":
        raise ValueError(f"Unexpected infrared input {path}")
    rows = []
    for center, inner, outer in zip(radii, edges[:-1], edges[1:]):
        values = image[(radius >= inner) & (radius < outer)]
        valid = values[np.isfinite(values)]
        face_on_area_arcsec2 = np.pi * (outer**2 - inner**2)
        area_pc2 = face_on_area_arcsec2 * (1e6 * distance_mpc * np.deg2rad(1/3600))**2
        row = {"map": path.name, "radius_arcsec": center, "inner_arcsec": inner, "outer_arcsec": outer,
               "finite_pixels": valid.size, "pixels": values.size,
               "finite_area_over_nominal": valid.size * pixel_area / (face_on_area_arcsec2 * np.cos(inclination)),
               "nonzero_finite_pixels": np.count_nonzero(valid), "sigma_hi_msun_pc2": None,
               "median_irac_mjy_sr": None}
        if radio:
            row["sigma_hi_msun_pc2"] = valid.sum() * scale * HI_MASS_PER_FLUX * distance_mpc**2 / area_pc2
        elif valid.size:
            row["median_irac_mjy_sr"] = float(np.median(valid))
        rows.append(row)
    return meta, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("littlethings_directory", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    with ZipFile(args.littlethings_directory / "iorio2017/finalrot.zip") as z:
        radii = np.loadtxt(io.BytesIO(z.read("finalrot/ddo52_onlinetab.txt")), usecols=(0,))
    mids = (radii[1:] + radii[:-1]) / 2
    edges = np.r_[max(0, 2 * radii[0] - mids[0]), mids, 2 * radii[-1] - mids[-1]]
    rows, inputs = [], []
    for name in ("DDO52_NA_X0_P_R.FITS", "DDO52_R_X0_P_R.FITS", "ddo52_irac1.fits"):
        meta, rings = measure(args.littlethings_directory / "ddo52" / name, radii, edges)
        rows.extend(rings)
        inputs.append(meta)
    with (args.output_directory / "ddo52_rings.csv").open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (args.output_directory / "ddo52_maps.json").open("x") as out:
        json.dump(inputs, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
