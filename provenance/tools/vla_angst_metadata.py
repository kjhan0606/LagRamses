"""Cross-match VLA-ANGST coordinates using only the published imaging metadata."""
import argparse
import csv
from pathlib import Path
import re

import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u

ROOT = Path("provenance/results")


def read_csv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def position(rows, ra, dec, sexagesimal=False):
    unit = (u.hourangle, u.deg) if sexagesimal else u.deg
    return SkyCoord([row[ra] for row in rows], [row[dec] for row in rows], unit=unit)


def write_csv(path, rows):
    with path.open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def normalize(name):
    return re.sub(r"(?<=\d)[a-z]$", "", name).replace("−", "-").strip()


def parse_tables(galaxies, beams):
    coords = re.compile(
        r"(\d{2}:\d{2}:\d{2}\.\d+)\s+([+-]?\d{2}:\d{2}:\d{2})\s+(\d+\.\d+)[a-z]?\s+(\d+\.\d+)"
    )
    targets = {}
    for line in galaxies.splitlines():
        m = coords.search(line)
        if m is not None:
            name = normalize(re.split(r"\s{2,}",line[:m.start()].strip())[0])
            ra, dec, dist, diameter = m.groups()
            if name in targets:
                raise ValueError(f"Duplicate survey position for {name}")
            targets[name] = dict(name=name, ra=ra, dec=dec, distance_mpc=float(dist),
                                 optical_diameter_kpc=float(diameter))
    name = None
    measured = set()
    for line in beams.splitlines():
        tokens = line.split()
        if "Natural" in tokens:
            i = tokens.index("Natural")
            raw = " ".join(tokens[:i])
            name = normalize(raw)
            targets[name]["hi_detected"] = int(re.search(r"(?<=\d)[a-z]$", raw) is None)
            targets[name]["nature"] = "spiral_arm_candidate" if name=="AO 0952+69" else "galaxy"
            targets[name]["natural_major_arcsec"] = float(tokens[i+1])
            targets[name]["natural_minor_arcsec"] = float(tokens[i+2])
            targets[name]["natural_pa_deg"] = float(tokens[i+3])
        elif tokens and tokens[0]=="Robust":
            targets[name]["robust_major_arcsec"] = float(tokens[1])
            targets[name]["robust_minor_arcsec"] = float(tokens[2])
            targets[name]["robust_pa_deg"] = float(tokens[3])
            measured.add(name)
    if len(targets)!=35 or measured!=targets.keys():
        raise ValueError("Expected the complete survey and both beam weightings")
    if sum(r["hi_detected"] for r in targets.values())!=29:
        raise ValueError("Expected 29 detections including the possible spiral-arm feature")
    return list(targets.values())


def match(targets, stellar):
    prior = read_csv(ROOT/"rar_feature_sample_20261203/centres.csv")
    lvhis = read_csv(ROOT/"lvhis_inputs/positions.csv")
    halogas = read_csv(ROOT/"halogas_1762090/screen.csv")
    mhongoose = read_csv(ROOT/"mhongoose_centres/geometry.csv")
    stars = read_csv(stellar)
    catalogues = [
        (position(prior,"ra_deg","dec_deg"), [r["catalogue"]+" "+r["name"] for r in prior]),
        (position(lvhis,"ra","dec"), ["LVHIS "+r["name"] for r in lvhis]),
        (position(halogas,"ra","dec"), ["HALOGAS "+r["name"] for r in halogas]),
        (position(mhongoose,"survey_ra","survey_dec",True), ["MHONGOOSE "+r["galaxy"] for r in mhongoose]),
        (position(mhongoose,"centre_ra","centre_dec",True), ["MHONGOOSE "+r["galaxy"] for r in mhongoose]),
    ]
    ir = position(stars,"ra","dec")
    output = []
    for target, p in zip(targets,position(targets,"ra","dec",True)):
        closest = []
        for coords, names in catalogues:
            sep = p.separation(coords).arcsec
            j = int(np.argmin(sep))
            closest.append((float(sep[j]),names[j]))
        previous, name = min(closest)
        distance = p.separation(ir).arcsec
        j = int(np.argmin(distance))
        unique = np.count_nonzero(distance<=120.) == 1
        output.append(dict(**target, prior_name=name, prior_arcsec=previous,
                           s4g_name=stars[j]["object"] if unique else "",
                           s4g_arcsec=float(distance[j]), s4g_unique=int(unique),
                           min_axis_ratio_natural=target["natural_major_arcsec"]/32.,
                           min_axis_ratio_robust=target["robust_major_arcsec"]/32.,
                           metadata_candidate=int(previous>120. and unique and target["hi_detected"]
                                                  and target["nature"]=="galaxy")))
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("galaxies",type=Path)
    parser.add_argument("beams",type=Path)
    parser.add_argument("stellar",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    targets = parse_tables(args.galaxies.read_text(),args.beams.read_text())
    write_csv(args.output,match(targets,args.stellar))


if __name__=="__main__":
    main()
