"""Rank high-resolution WALLABY targets by imaging metadata with velocities withheld."""
import argparse
import csv
from itertools import chain
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord

RESULTS = Path("provenance/results")
INPUT = RESULTS / "wallaby_dr2_morphology_inputs/morphology.csv"
BEAM = 12.
PIXEL = 2.
OUTER_RADIUS = 104.
GAP = 32.


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def coordinates(rows, ra, dec, ra_unit=u.deg):
    return SkyCoord([r[ra] for r in rows], [r[dec] for r in rows], unit=(ra_unit, u.deg))


def prior_catalogues():
    old = read(RESULTS / "rar_feature_sample_20261203/centres.csv")
    meerkat = read(RESULTS / "mhongoose_centres/geometry.csv")
    lvhis = read(RESULTS / "lvhis_inputs/positions.csv")
    halogas = read(RESULTS / "halogas_1762090/screen.csv")
    prior = [
        (coordinates(old, "ra_deg", "dec_deg"), [r["name"] for r in old]),
        (coordinates(meerkat, "survey_ra", "survey_dec", u.hourangle), [r["galaxy"] for r in meerkat]),
        (coordinates(meerkat, "centre_ra", "centre_dec", u.hourangle), [r["galaxy"] for r in meerkat]),
        (coordinates(lvhis, "ra", "dec"), [r["name"] for r in lvhis]),
        (coordinates(halogas, "ra", "dec"), [r["name"] for r in halogas]),
    ]
    if [len(rows) for rows in (old, meerkat, lvhis, halogas)] != [216, 16, 87, 24]:
        raise ValueError("The comparison catalogue membership changed")
    return SkyCoord(list(chain.from_iterable(c for c, _ in prior))), list(chain.from_iterable(n for _, n in prior))


def evaluate(stellar):
    hi = read(INPUT)
    infrared = read(stellar)
    if len(hi) != 80 or len({r["name"] for r in hi}) != len(hi) or len(infrared) != 2352:
        raise ValueError("Unexpected WALLABY or S4G catalogue size")
    sky = coordinates(hi, "ra", "dec")
    stars = coordinates(infrared, "ra", "dec")
    previous, names = prior_catalogues()
    nearest, prior_distance, _ = sky.match_to_catalog_sky(previous)
    rows = []
    for i, (source, centre) in enumerate(zip(hi, sky, strict=True)):
        sep = centre.separation(stars).arcsec
        match = int(np.argmin(sep))
        nmatch = int(np.count_nonzero(sep <= 120.))
        major, minor = (float(source[k]) for k in ("ell_maj", "ell_min"))
        if not 0 < minor <= major or not np.isfinite([minor, major]).all():
            raise ValueError(f"Invalid H I ellipse for {source['name']}")
        q = minor / major
        projected = BEAM / q
        width_x = 1 + float(source["x_max"]) - float(source["x_min"])
        width_y = 1 + float(source["y_max"]) - float(source["y_min"])
        if min(width_x, width_y) <= 0:
            raise ValueError(f"Invalid bounding rectangle for {source['name']}")
        diagonal = PIXEL * np.hypot(width_x, width_y)
        possible = (prior_distance[i].arcsec > 120. and nmatch == 1 and sep[match] <= 45.
                    and diagonal >= 2 * OUTER_RADIUS and projected <= GAP)
        rows.append(dict(name=source["name"], catalogue_id=source["id"], ra=centre.ra.deg, dec=centre.dec.deg,
                         nearest_prior=names[nearest[i]], prior_arcsec=prior_distance[i].arcsec,
                         s4g=infrared[match]["object"] if nmatch else "", s4g_arcsec=sep[match],
                         s4g_matches_120=nmatch, hi_q=q, nominal_beam_over_q_arcsec=projected,
                         hi_bounding_diagonal_arcsec=diagonal, review_moment0=int(possible),
                         nominal_two_beams_per_gap=int(possible and 2 * projected <= GAP)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("s4g", type=Path)
    args = parser.parse_args()
    rows = evaluate(args.s4g)
    with Path("screen.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    candidates = [r for r in rows if r["review_moment0"]]
    print("Catalogued sources", len(rows), "review moment-0", len(candidates))
    for r in sorted(candidates, key=lambda r: -r["hi_bounding_diagonal_arcsec"]):
        print(r["name"], r["s4g"], r["hi_bounding_diagonal_arcsec"], r["nominal_beam_over_q_arcsec"])


if __name__ == "__main__":
    main()
