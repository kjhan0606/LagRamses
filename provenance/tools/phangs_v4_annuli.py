"""Extract only annulus geometry and baryonic surface densities from PHANGS v4.0."""
import argparse
import csv
import hashlib
import io
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

BASE = "https://www.canfar.net/storage/vault"
FOLDER = "/phangs/RELEASES/Sun_etal_2022/v4p0_public_release"
SUFFIX = "_annulus_0p5kpc.ecsv"
FIELDS = ("r_gal", "Sigma_star", "Sigma_atom", "Sigma_mol")
GEOMETRY = ("RA_DEG", "DEC_DEG", "DIST_MPC", "INCL_DEG", "PA_DEG")


def fetch(url):
    for attempt in range(3):
        try:
            with urlopen(url, timeout=45) as response:
                return response.read()
        except OSError:
            if attempt == 2:
                raise


def list_names():
    html = fetch(BASE + "/list" + FOLDER).decode()
    entries = re.findall(r'rows\.push\(\["","([^"]+)"', html)
    if not entries:
        raise ValueError("No first-page entries in the release index")
    while True:
        cursor = "vos://cadc.nrc.ca~vault" + FOLDER + "/" + entries[-1]
        query = urlencode({"pageSize": 400, "startURI": cursor})
        page = fetch(BASE + "/page" + FOLDER + "?" + query).decode()
        names = [row[1] for row in csv.reader(io.StringIO(page)) if row]
        if not names:
            break
        if set(names).intersection(entries):
            raise ValueError("Index pagination repeated a name")
        entries.extend(names)
    names = sorted(n for n in entries if n.endswith(SUFFIX))
    if len(names) != 80:
        raise ValueError(f"Expected 80 radial tables, found {len(names)}")
    return names


def extract(filename):
    host = filename.removesuffix(SUFFIX)
    url = BASE + "/file" + FOLDER + "/" + filename
    data = fetch(url)
    lines = data.decode().splitlines()
    if lines[0] != "# %ECSV 1.0" or f"# - {{GALAXY: {host}}}" not in lines:
        raise ValueError(f"Unexpected table for {host}")
    header = "\n".join(line for line in lines if line.startswith("#"))
    metadata = {}
    for k in GEOMETRY:
        metadata[k] = float(re.search(r"^# - \{" + k + r": ([-+.0-9Ee]+)\}$", header, re.M)[1])
    for field in FIELDS:
        unit = "kpc" if field == "r_gal" else "solMass / pc2"
        if f"name: {field}, unit: {unit}," not in header:
            raise ValueError(f"Unexpected {field} unit in {host}")
    if "# delimiter: ','" not in lines:
        raise ValueError(f"Unexpected ECSV delimiter in {host}")
    records = csv.reader((line for line in lines if line and not line.startswith("#")), delimiter=",")
    names = next(records)
    indices = [names.index(k) for k in FIELDS]
    profile = []
    for row in records:
        if len(row) != len(names):
            raise ValueError(f"Incorrect field count in {host}")
        profile.append([host, *(row[i] for i in indices)])
    if not profile:
        raise ValueError(f"Empty profile for {host}")
    return [host, *metadata.values(), len(profile), url, hashlib.sha256(data).hexdigest()], profile


def main(destination):
    names = list_names()
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(extract, names))
    destination.mkdir(exist_ok=False)
    with (destination / "sources.csv").open("x") as meta, (destination / "annuli.csv").open("x") as annuli:
        m, a = [csv.writer(f, lineterminator="\n") for f in (meta, annuli)]
        m.writerow(["galaxy", *GEOMETRY, "n_annuli", "url", "sha256"])
        a.writerow(["galaxy", *FIELDS])
        for host, profile in results:
            m.writerow(host)
            a.writerows(profile)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    main(parser.parse_args().destination)
