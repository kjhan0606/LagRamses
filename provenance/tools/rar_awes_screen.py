"""Screen the AWES catalogue for radial sampling without reading rotation speeds."""

import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord

from rar_wallaby_dr2_screen import RESULTS, coordinates, prior_catalogues, read

COLUMNS = ["AWES", "AName1", "AName2", "Nrings", "Nres", "Inter", "EdgeOn"]
PAPER_EXAMPLES = {
    "AHCJ122012.3+580533", "AHCJ123406.1+353102", "AHCJ115655.6+573050", "AHCJ134944.3+395903",
    "AHCJ012311.4+333150", "AHCJ135950.4+381121", "AHCJ024507.2+330206",
}


def catalogue(path):
    lines = (line for line in path.read_text().splitlines() if line and not line.startswith("#"))
    reader = csv.DictReader(lines, delimiter="\t")
    if reader.fieldnames != COLUMNS:
        raise ValueError("Expected the seven registered metadata fields only")
    rows = [{key: value.strip() for key, value in row.items()} for row in reader if row["AWES"].startswith("AHCJ")]
    if len(rows) != 568 or len({row["AWES"] for row in rows}) != len(rows):
        raise ValueError("Expected one catalogue row for every published AWES source")
    return rows


def source_position(identifier):
    match = re.fullmatch(r"AHCJ(\d{2})(\d{2})(\d{2}\.\d)([+-]\d{2})(\d{2})(\d{2})(?:_\d+)?", identifier)
    if match is None:
        raise ValueError(f"Unrecognized coordinate identifier {identifier}")
    h, m, s, d, dm, ds = match.groups()
    return f"{h}:{m}:{s}", f"{d}:{dm}:{ds}"


def catalogue_alias(name):
    match = re.fullmatch(r"(NGC|IC|UGC|PGC)\s*0*(\d+)", name.strip().upper())
    return f"{match[1]}{int(match[2])}" if match else None


def screen(awes, stellar):
    rows = catalogue(awes)
    radec = [source_position(row["AWES"]) for row in rows]
    ra, dec = zip(*radec, strict=True)
    sky = SkyCoord(list(ra), list(dec), unit=(u.hourangle, u.deg))
    prior, names = prior_catalogues()
    wallaby = read(RESULTS / "rar_wallaby_dr2_screen_1765059/screen.csv")
    if len(wallaby) != 80:
        raise ValueError("Expected the registered WALLABY high-resolution list")
    older = SkyCoord([*prior, *coordinates(wallaby, "ra", "dec")])
    older_names = names + [row["name"] for row in wallaby]
    prior_aliases = {alias for name in older_names if (alias := catalogue_alias(name))}
    nearest, previous_sep, _ = sky.match_to_catalog_sky(older)
    infrared = read(stellar)
    if len(infrared) != 2352:
        raise ValueError("Expected the registered S4G catalogue")
    stars = coordinates(infrared, "ra", "dec")
    counts = dict(awes_sources=len(rows), at_least_seven_reported_rings=0, at_least_thirteen_reported_rings=0,
                  no_prior_overlap_or_paper_example=0, unflagged_geometry=0, shortlist=0)
    for i, (row, centre) in enumerate(zip(rows, sky, strict=True)):
        rings = int(row["Nrings"])
        prior_name = any(catalogue_alias(row[key]) in prior_aliases for key in ("AName1", "AName2"))
        eligible = rings >= 13
        keep_new = eligible and previous_sep[i].arcsec > 120 and not prior_name and row["AWES"] not in PAPER_EXAMPLES
        keep_geometry = keep_new and row["Inter"] == row["EdgeOn"] == "0"
        sep = centre.separation(stars).arcsec
        nmatch = int(np.count_nonzero(sep <= 120.0))
        closest = int(np.argmin(sep))
        keep = keep_geometry and nmatch == 1 and sep[closest] <= 45.0
        counts["at_least_seven_reported_rings"] += rings >= 7
        counts["at_least_thirteen_reported_rings"] += eligible
        counts["no_prior_overlap_or_paper_example"] += int(keep_new)
        counts["unflagged_geometry"] += int(keep_geometry)
        counts["shortlist"] += int(keep)
        row.update(ra_deg=centre.ra.deg, dec_deg=centre.dec.deg, nearest_previous=older_names[nearest[i]],
                   previous_arcsec=float(previous_sep[i].arcsec), previous_alias_match=int(prior_name),
                   illustration_in_source_paper=int(row["AWES"] in PAPER_EXAMPLES),
                   s4g=infrared[closest]["object"] if nmatch else "", s4g_arcsec=float(sep[closest]),
                   s4g_matches_within_120=nmatch, review_moment0=int(keep))
    return rows, counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("awes", type=Path)
    parser.add_argument("s4g", type=Path)
    args = parser.parse_args()
    sample, counts = screen(args.awes, args.s4g)
    with Path("screen.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(sample[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(sample)
    print(json.dumps(counts, indent=2))
