"""Retrieve only the high-resolution integrated H I maps of the registered candidates."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
from pathlib import Path
from urllib.parse import unquote, urlencode, urlparse
from urllib.request import urlopen
import xml.etree.ElementTree as ET

CADC = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca"
TAP = CADC + "/argus/sync"
DATALINK = CADC + "/caom2ops/datalink"
LIMIT = 10 * 1024**2
QUERY = """SELECT obs_id, obs_publisher_did, s_resolution
FROM ivoa.ObsCore
WHERE obs_collection='WALLABY' AND obs_publisher_did LIKE '%/source_data%High-Res%'
"""


def request(service, params, limit):
    with urlopen(service + "?" + urlencode(params), timeout=16) as response:
        payload = response.read(limit + 1)
    if len(payload) > limit:
        raise ValueError("Unexpectedly large archive response")
    return payload


def maps(plane, suffix="_mom0.fits"):
    table = ET.fromstring(request(DATALINK, {"ID": plane}, LIMIT)).find(".//{*}TABLE")
    if table is None:
        raise ValueError(f"CADC DataLink returned no table for {plane}")
    keys = [item.attrib["name"] for item in table.findall("{*}FIELD")]
    rows = [dict(zip(keys, (c.text or "" for c in line), strict=True)) for line in table.findall(".//{*}TR")]
    return [row for row in rows if row["semantics"] == "#this" and row["content_type"] == "application/fits"
            and unquote(urlparse(row["access_url"]).path).lower().endswith(suffix)]


def save_map(source, plane, output, *, high_resolution):
    matches = maps(plane["obs_publisher_did"])
    if len(matches) != 1:
        raise ValueError(f"Expected one moment-0 FITS for {source['name']}")
    link, = matches
    url = link["access_url"]
    parts = urlparse(url)
    if parts.scheme != "https" or not parts.hostname.endswith(".canfar.net"):
        raise ValueError(f"Unexpected CADC download path for {source['name']}")
    size = int(link["content_length"])
    if not 0 < size < LIMIT:
        raise ValueError(f"Unexpected file size for {source['name']}")
    name = Path(unquote(parts.path)).name
    if not name.startswith(plane["obs_id"] + "_") or ("High-Res" in name) != high_resolution:
        raise ValueError(f"Unexpected FITS name for {source['name']}")
    path = output / name
    if path.exists():
        raw = path.read_bytes()
    else:
        with urlopen(url, timeout=22) as response:
            raw = response.read(size + 1)
        if len(raw) != size or not raw.startswith(b"SIMPLE  ="):
            raise ValueError(f"Invalid FITS download for {source['name']}")
        with path.open("xb") as stream:
            stream.write(raw)
    if len(raw) != size or not raw.startswith(b"SIMPLE  ="):
        raise ValueError(f"Invalid local FITS for {source['name']}")
    return dict(name=source["name"], s4g=source["s4g"], plane=plane["obs_publisher_did"], url=url,
                file=name, bytes=size, sha256=hashlib.sha256(raw).hexdigest())


def main(screen, output, manifest, *, standard=False):
    with screen.open(newline="") as stream:
        candidates = [r for r in csv.DictReader(stream) if r["review_moment0"] == "1"]
    query = QUERY
    if standard:
        selected = {"NGC4808", "PGC045650", "NGC5054"}
        candidates = [r for r in candidates if r["s4g"] in selected]
        if {r["s4g"] for r in candidates} != selected:
            raise ValueError("Missing a registered beam and coverage candidate")
        query = QUERY.replace("LIKE '%/source_data%High-Res%'", "LIKE '%/source_data%'") + (
            "AND obs_publisher_did NOT LIKE '%High-Res%' AND dataproduct_type='image'"
        )
    remote = request(TAP, dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query), LIMIT)
    planes = list(csv.DictReader(io.StringIO(remote.decode("utf-8"))))
    queries = []
    for source in candidates:
        name = source["name"].replace(" ", "_")
        matching = [r for r in planes if r["obs_id"] == name]
        if len(matching) != 1:
            raise ValueError(f"Expected exactly one source-data plane for {name}: {matching}")
        queries.append((source, matching[0]))
    output.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as workers:
        rows = list(workers.map(lambda pair: save_map(*pair, output, high_resolution=not standard), queries))
    with manifest.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), "moment-0 FITS files,", sum(row["bytes"] for row in rows), "bytes")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("screen", "output", "manifest"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--standard", action="store_true")
    args = cli.parse_args()
    main(args.screen, args.output, args.manifest, standard=args.standard)
