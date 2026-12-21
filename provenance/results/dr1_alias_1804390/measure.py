"""Crossmatch the imaging-selected DR1 fields to prior observational samples."""
import csv
import math
import re
from collections import defaultdict
from pathlib import Path


def read(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))


def normalize(name):
    key = "".join(name.upper().split())
    key = re.sub(r"^LEDA(?=\d)", "PGC", key)
    return re.sub(r"\d+", lambda m: str(int(m.group())), key)


def separation(ra, dec, other_ra, other_dec):
    # Haversine form also works across the RA origin.
    a, b, c, d = map(math.radians, (ra, dec, other_ra, other_dec))
    hav = math.sin((b-d)/2)**2 + math.cos(b)*math.cos(d)*math.sin((a-c)/2)**2
    return math.degrees(2*math.asin(min(1, math.sqrt(hav))))*3600


def degrees(text):
    major, minutes, seconds = map(float,text.split())
    return math.copysign(abs(major)+minutes/60+seconds/3600,major)


def catalogues():
    samples = defaultdict(list)
    for row in read("centres.csv"):
        samples[row["catalogue"]].append((row["name"],float(row["ra_deg"]),float(row["dec_deg"])))
    for label,filename,cols in [
        ("PHANGS annuli","sources.csv",("galaxy","RA_DEG","DEC_DEG")),
        ("WALLABY DR2 high resolution","morphology.csv",("name","ra","dec")),
    ]:
        for row in read(filename):
            samples[label].append((row[cols[0]], float(row[cols[1]]),float(row[cols[2]])))
    for line in Path("geometry.tsv").read_text().splitlines():
        if line.startswith(("NGC","IC")):
            name, ra, dec, _, _ = line.split("\t")
            samples["VERTICO geometry"].append((name,15*degrees(ra),degrees(dec)))
    assert len(samples["SPARC"]) == 175 and len(samples["LITTLE THINGS"]) == 41
    assert len(samples["VERTICO geometry"]) == 37 and len(samples["WALLABY DR2 high resolution"]) == 80
    assert all(len(v) == len({s[0] for s in v}) for v in samples.values())
    return samples


def main():
    samples = catalogues()
    aliases = defaultdict(set)
    for row in read("aliases.csv"):
        aliases[row["wallaby"]].add(normalize(row["alias"]))
    groups = {r["name"]:r for r in read("kt_group_matches.csv")}
    plausible = defaultdict(set)
    for row in read("crossmatch.csv"):
        plausible[row["name"]].add(normalize(row["main_id"]))
    records = []
    for target in read("centers.csv"):
        name = target["name"]
        ra, dec = float(target["optical_ra"]), float(target["optical_dec"])
        ids = aliases[name] | {normalize(name),normalize(groups[name]["common_name"])}
        for label,sample in samples.items():
            distances = sorted((separation(ra,dec,a,b),n) for n,a,b in sample)
            matched = [n for n,_,_ in sample if normalize(n) in ids]
            alt = [n for n,_,_ in sample if normalize(n) in plausible[name]-ids]
            records.append(dict(target=name,pgc=groups[name]["pgc"],sample=label,entries=len(sample),
                alias_match="|".join(matched),other_cone_id_match="|".join(alt),
                nearest=distances[0][1],nearest_arcsec=distances[0][0],
                within_120arcsec="|".join(n for d,n in distances if d<=120)))
    assert len(records)==7*5
    with open("overlap.csv","x",newline="") as stream:
        writer=csv.DictWriter(stream,records[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


if __name__ == "__main__":
    main()
