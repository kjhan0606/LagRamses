"""Check the original three sky apertures on VIVA integrated H I maps."""
import csv
from itertools import product
from pathlib import Path
import sys

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from rar_wallaby_dr2_screen import coordinates, prior_catalogues, read
from rar_wallaby_mom0_geometry import PHI, RADII, beam_width, geometry, ray_support


def write(path, records):
    fields = list(dict.fromkeys(key for row in records for key in row))
    with Path(path).open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def screen(directory, s4g):
    lines = (directory/"geometry.tsv").read_text().splitlines()
    targets = [line.split("\t") for line in lines if line.startswith(("NGC", "IC"))]
    if len({row[0].strip() for row in targets}) != len(targets) or len(targets) != 37:
        raise ValueError("Wrong VERTICO III parent catalogue")
    stars = read(s4g)
    star_sky = coordinates(stars, "ra", "dec")
    old, _ = prior_catalogues()
    results = Path("provenance/results")
    phangs = coordinates(read(results/"phangs_v4_annuli/sources.csv"), "RA_DEG", "DEC_DEG")
    wallaby = coordinates(read(results/"rar_wallaby_dr2_screen_1765059/screen.csv"), "ra", "dec")
    summaries, cases = [], []
    for galaxy, ra, dec, inclination, pa in targets:
        name = galaxy.strip()
        centre = SkyCoord(ra, dec, unit=(u.hourangle, u.deg))
        q = np.cos(np.deg2rad(float(inclination)))
        nearest = centre.separation(star_sky).arcsec
        index = nearest.argmin()
        nmatch = int(np.count_nonzero(nearest <= 120))
        associated = (nmatch == 1 and nearest[index] <= 45)
        record = dict(galaxy=name, s4g_nearest=stars[index]["object"], s4g_sep_arcsec=nearest[index],
                      s4g_within_120=nmatch, unique_counterpart=int(associated),
                      prior_min_arcsec=min(centre.separation(cat).arcsec.min() for cat in (old, phangs, wallaby)))
        summaries.append(record)
        path = directory/f"{name}_viva_hi_15as_np_round_reproj_mom0_Jyb-1kms-1.fits"
        if not path.exists():
            if name != "NGC4293":
                raise FileNotFoundError(path)
            record["status"] = "standard_product_unavailable"
            continue
        image, header = fits.getdata(path, header=True)
        if image.ndim != 2 or header["BUNIT"].strip() != "K km/s":
            raise ValueError(f"Unexpected integrated intensity map for {name}")
        wcs = WCS(header).celestial
        component, _, _, share = geometry(image, wcs, centre)
        major, minor = [3600*header[key] for key in ("BMAJ", "BMIN")]
        if not 0 < minor <= major or not np.isfinite(header["BPA"]):
            raise ValueError("Invalid restoring beam")
        available = [("catalogue", centre)]
        if associated:
            available.append(("S4G", star_sky[index]))
        common = np.ones(len(PHI), bool)
        widest = 0.
        for (label, origin), dq, dpa in product(available, (-.05, 0., .05), (-5., 0., 5.)):
            ratio = min(1., q+dq)
            angle = (float(pa)+dpa) % 180
            width, _ = beam_width(major, minor, header["BPA"], angle, ratio)
            pairs = ray_support(component, wcs, origin, ratio, angle)
            common &= pairs.all(axis=0)
            widest = max(widest, width.max())
            cases.append(dict(galaxy=name, centre=label, dq=dq, dpa=dpa, worst_fwhm=width.max(),
                              **{f"mask_{r:.0f}":"".join("1" if flag else "0" for flag in row)
                                 for r, row in zip(RADII, pairs, strict=True)}))
        common &= common[::-1].copy()
        coverage = common[len(common)//2] and common.sum() >= 7
        resolved = 2*widest <= min(np.diff(RADII))
        record.update(status="measured", beam_major_arcsec=major, beam_minor_arcsec=minor,
                      worst_beam_arcsec=widest, beam_pass=int(resolved),
                      intensity_component_fraction=share, common_pairs=common.sum(), coverage_pass=int(coverage),
                      imaging_pass=int(associated and coverage and resolved))
    write("summary.csv", summaries)
    write("geometries.csv", cases)


if __name__ == "__main__":
    screen(Path(sys.argv[1]), Path(sys.argv[2]))
