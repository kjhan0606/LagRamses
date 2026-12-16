"""Locate missing high-resolution ray pairs in the standard WALLABY moment-zero maps."""
import argparse
import csv
import hashlib
from itertools import product
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_area

from rar_wallaby_mom0_geometry import RADII, axes, beam_width, geometry, ray_support, read


def load(entry, directory, centre):
    path = directory / entry["file"]
    if path.stat().st_size != int(entry["bytes"]) or hashlib.sha256(path.read_bytes()).hexdigest() != entry["sha256"]:
        raise ValueError(f"Unexpected integrated intensity file at {path}")
    array, header = fits.getdata(path, header=True)
    array = array.squeeze()
    wcs = WCS(header).celestial
    if array.ndim != 2 or header["BUNIT"] != "Jy/beam*Hz":
        raise ValueError(f"Unexpected type or units of {path}")
    component, q, pa, _ = geometry(array, wcs, centre)
    return array, wcs, header, component, q, pa


def flux(product, centre, q, pa):
    image, wcs, header, component, _, _ = product
    y, x = np.where(component)
    sky = wcs.pixel_to_world(x, y).transform_to(centre.skyoffset_frame())
    xy = np.stack((sky.lon.arcsec, sky.lat.arcsec), axis=1)
    disc = (xy @ axes(pa).T) / [1., q]
    inside = np.linalg.norm(disc, axis=1) <= RADII[-1]
    beam_area = np.pi * float(header["BMAJ"]) * float(header["BMIN"]) / (4 * np.log(2))
    return float(image[y[inside], x[inside]].sum(dtype=np.float64) * proj_plane_pixel_area(wcs) / beam_area)


def beam(product, pa, q):
    header = product[2]
    major, minor = [3600. * float(header[key]) for key in ("BMAJ", "BMIN")]
    widths, _ = beam_width(major, minor, float(header["BPA"]), pa, q)
    return widths


def main(screen_path, high_manifest, low_manifest, high_dir, low_dir, s4g_path):
    screen = {r["name"]: r for r in read(screen_path)}
    infrared = {r["object"]: r for r in read(s4g_path)}
    high_metadata = {r["name"]: r for r in read(high_manifest)}
    low_metadata = read(low_manifest)
    if {r["s4g"] for r in low_metadata} != {"NGC4808", "PGC045650", "NGC5054"}:
        raise ValueError("Unexpected target set")
    records = []
    for entry in low_metadata:
        name = entry["name"]
        source = screen[name]
        star = infrared[entry["s4g"]]
        hi = SkyCoord(float(source["ra"]) * u.deg, float(source["dec"]) * u.deg)
        stars = SkyCoord(float(star["ra"]) * u.deg, float(star["dec"]) * u.deg)
        high = load(high_metadata[name], high_dir, hi)
        low = load(entry, low_dir, hi)
        q0, pa0 = high[4:6]
        for (label, centre), dq, dpa in product((("H_I_catalogue", hi), ("S4G", stars)),
                                                (-.05, 0., .05), (-5., 0., 5.)):
            q, pa = min(q0 + dq, 1.), pa0 + dpa
            if q <= 0:
                raise ValueError("Invalid axis-ratio sensitivity scenario")
            a = ray_support(high[3], high[1], centre, q, pa)
            b = ray_support(low[3], low[1], centre, q, pa)
            hf = flux(high, centre, q, pa)
            lf = flux(low, centre, q, pa)
            low_width = beam(low, pa, q)
            for i, radius in enumerate(RADII):
                records.append(dict(name=name, s4g=entry["s4g"], centre=label, dq=dq, dpa_deg=dpa,
                                    radius_arcsec=radius, high_pairs=int(a[i].sum()), standard_pairs=int(b[i].sum()),
                                    standard_only_pairs=int((b[i] & ~a[i]).sum()),
                                    high_only_pairs=int((a[i] & ~b[i]).sum()),
                                    both_pairs=int((a[i] & b[i]).sum()),
                                    standard_min_fwhm_arcsec=low_width.min(),
                                    standard_max_fwhm_arcsec=low_width.max(),
                                    high_flux_within_104_jy_hz=hf, standard_flux_within_104_jy_hz=lf))
    with Path("spatial_recovery.csv").open("x", newline="") as stream:
        out = csv.DictWriter(stream, list(records[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("screen", "high_manifest", "low_manifest", "high_dir", "low_dir", "s4g"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    main(args.screen, args.high_manifest, args.low_manifest, args.high_dir, args.low_dir, args.s4g)
