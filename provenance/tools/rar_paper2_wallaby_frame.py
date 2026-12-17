"""Select a WALLABY Pilot DR1 imaging review frame without velocities."""
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord

RESULTS = Path("provenance/results")
FRAME = RESULTS / "wallaby_dr1_paper2_frame/morphology.csv"
BEAM_ARCSEC = 30.0
PIXEL_ARCSEC = 6.0
MIN_DIAMETER = 6 * BEAM_ARCSEC
PRIOR_RADIUS = 120.0
# Each entry is an existing coordinate ledger, with no rotation-speed columns used.
PRIOR = (
    ("rar_feature_sample_20261203/centres.csv", "name", "ra_deg", "dec_deg", u.deg),
    ("mhongoose_centres/geometry.csv", "galaxy", "survey_ra", "survey_dec", u.hourangle),
    ("mhongoose_centres/geometry.csv", "galaxy", "centre_ra", "centre_dec", u.hourangle),
    ("lvhis_inputs/positions.csv", "name", "ra", "dec", u.deg),
    ("halogas_1762090/screen.csv", "name", "ra", "dec", u.deg),
    ("wallaby_dr2_morphology_inputs/morphology.csv", "name", "ra", "dec", u.deg),
    ("things_meta_1764128/screen.csv", "name", "ra", "dec", u.hourangle),
    ("vla_angst_metadata/screen.csv", "name", "ra", "dec", u.hourangle),
    ("mhongoose_dr3_screen_inputs/targets.csv", "galaxy", "ra", "dec", u.hourangle),
    ("rar_awes_screen_1765671/screen.csv", "AName1", "ra_deg", "dec_deg", u.deg),
)


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def coords(rows, ra, dec, ra_unit=u.deg):
    return SkyCoord([row[ra] for row in rows], [row[dec] for row in rows],
                    unit=(ra_unit, u.deg), frame="icrs")


def prior_coordinates():
    positions = []
    labels = []
    for filename, name, ra, dec, unit in PRIOR:
        rows = read_csv(RESULTS / filename)
        # Blank positions in a previously screened catalogue need an identity audit.
        valid = [row for row in rows if row[ra].strip() and row[dec].strip()
                 and row[ra].lower() != "nan" and row[dec].lower() != "nan"]
        print(f"Prior {filename}: {len(valid)} / {len(rows)} coordinates")
        positions.extend(coords(valid, ra, dec, unit))
        labels.extend(f"{filename.split('/')[0]}:{row[name]}" for row in valid)
    return SkyCoord(positions), labels


def main(optical_catalogue):
    detections = read_csv(FRAME)
    groups = defaultdict(list)
    for row in detections:
        groups[row["name"]].append(row)
    if len(detections) != 711 or len(groups) != 592:
        raise ValueError("Unexpected DR1 catalogue population")
    # Choose Hydra TR2 for repeat detections, regardless of size or kinematics.
    selected = []
    for name, group in sorted(groups.items()):
        if len(group) == 1:
            selected.append(group[0])
            continue
        if sorted(row["team_release"] for row in group) != ["Hydra TR1", "Hydra TR2"]:
            raise ValueError(f"Unexpected duplicate release for {name}")
        selected.append(next(row for row in group if row["team_release"] == "Hydra TR2"))

    sky = coords(selected, "ra", "dec")
    previous, labels = prior_coordinates()
    nearest, separation, _ = sky.match_to_catalog_sky(previous)
    infrared = read_csv(optical_catalogue)
    stars = coords(infrared, "ra", "dec")
    ir_match, ir_distance, _ = sky.match_to_catalog_sky(stars)
    results = []
    for i, row in enumerate(selected):
        width = (1 + float(row["x_max"]) - float(row["x_min"])) * PIXEL_ARCSEC
        height = (1 + float(row["y_max"]) - float(row["y_min"])) * PIXEL_ARCSEC
        major = float(row["ell_maj"])
        minor = float(row["ell_min"])
        if not (0 < minor <= major and width > 0 and height > 0):
            raise ValueError(f"Invalid morphology for {row['name']}")
        diagonal = np.hypot(width, height)
        prior = separation[i].arcsec <= PRIOR_RADIUS
        if prior:
            disposition = "prior_coordinate_match"
        elif diagonal < MIN_DIAMETER:
            disposition = "insufficient_mask_extent"
        else:
            disposition = "review_imaging"
        results.append(dict(
            name=row["name"], id=row["id"], catalogue_id=row["catalogue_id"],
            team_release=row["team_release"], ra=row["ra"], dec=row["dec"],
            release_detections=len(groups[row["name"]]),
            mask_diagonal_arcsec=diagonal, hi_ellipse_q=minor / major,
            nearest_prior=labels[nearest[i]], prior_arcsec=separation[i].arcsec,
            nearest_s4g=infrared[ir_match[i]]["object"],
            s4g_arcsec=ir_distance[i].arcsec, disposition=disposition,
        ))
    with Path("frame.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print(f"{len(detections)} detections, {len(results)} unique source names")
    for reason, number in sorted(Counter(r["disposition"] for r in results).items()):
        print(reason, number)
    for row in results:
        if row["disposition"] == "review_imaging":
            print(row["name"], row["team_release"],
                  round(row["mask_diagonal_arcsec"], 1), row["nearest_s4g"],
                  round(row["s4g_arcsec"], 1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("s4g", type=Path)
    main(parser.parse_args().s4g)
