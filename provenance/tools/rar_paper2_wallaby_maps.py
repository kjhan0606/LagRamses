"""Download only registered WALLABY Pilot DR1 integrated-intensity maps."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
from pathlib import Path
from urllib.parse import unquote, urlparse
from urllib.request import urlopen

from rar_wallaby_mom0_fetch import TAP, LIMIT, maps, request

QUERY = """SELECT obs_id, obs_publisher_did, s_resolution
FROM ivoa.ObsCore
WHERE obs_collection='WALLABY' AND obs_publisher_did LIKE '%/source_data%'"""
TOTAL_LIMIT = 256 * 1024**2


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def locate(source, planes):
    name = source["name"].replace(" ", "_")
    release = source["team_release"].replace(" ", "_")
    # CASDA's high-resolution NGC4808 catalogue uses a different
    # spelling from the verified CADC source-data release identifier.
    if release == "NGC4808_High-Res_TR1":
        release = "NGC_4808_High-Res_TR1"
    suffix = f"/source_data_{release}"
    matched = [plane for plane in planes.get(name, [])
               if plane["obs_publisher_did"].endswith(suffix)]
    result = dict(name=source["name"], id=source["id"],
                  team_release=source["team_release"], plane="", url="",
                  file="", bytes=0, sha256="", status="unavailable", detail="")
    try:
        if len(matched) != 1:
            raise ValueError(f"Expected one release-specific plane, found {len(matched)}")
        plane, = matched
        result["plane"] = plane["obs_publisher_did"]
        links = maps(result["plane"])
        if len(links) != 1:
            raise ValueError(f"Expected one moment-zero map, found {len(links)}")
        link, = links
        url = link["access_url"]
        parts = urlparse(url)
        filename = Path(unquote(parts.path)).name
        expected = f"{name}_{release}_mom0.fits"
        if (parts.scheme != "https" or not parts.hostname.endswith(".canfar.net")
                or filename != expected):
            raise ValueError("Unexpected release-specific moment-zero URL")
        size = int(link["content_length"])
        if not 0 < size <= LIMIT:
            raise ValueError(f"Map size outside the per-file limit: {size}")
        result.update(url=url, file=filename, bytes=size, status="located")
    except (ValueError, OSError) as error:
        result["detail"] = str(error)
    return result


def download(row, destination):
    if row["status"] != "located":
        return row
    try:
        with urlopen(row["url"], timeout=35) as response:
            payload = response.read(row["bytes"] + 1)
        if len(payload) != row["bytes"] or not payload.startswith(b"SIMPLE  ="):
            raise ValueError("Invalid integrated-intensity FITS download")
        with (destination / row["file"]).open("xb") as stream:
            stream.write(payload)
        row.update(sha256=hashlib.sha256(payload).hexdigest(), status="downloaded")
    except (ValueError, OSError) as error:
        row.update(status="download_failed", detail=str(error))
    return row


def main(frame, destination, expected):
    sources = [row for row in read_csv(frame) if row["disposition"] == "review_imaging"]
    if len(sources) != expected:
        raise ValueError("The registered imaging review population changed")
    raw = request(TAP, dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=QUERY), LIMIT)
    planes = {}
    for plane in csv.DictReader(io.StringIO(raw.decode("utf-8"))):
        planes.setdefault(plane["obs_id"], []).append(plane)
    with ThreadPoolExecutor(max_workers=4) as workers:
        rows = list(workers.map(lambda source: locate(source, planes), sources))
        write_csv(Path("located.csv"), rows)
        total = sum(row["bytes"] for row in rows)
        if total > TOTAL_LIMIT:
            raise ValueError(f"Requested H I maps exceed the total storage cap: {total}")
        destination.mkdir()
        outputs = list(workers.map(lambda row: download(row, destination), rows))
    write_csv(Path("manifest.csv"), outputs)
    downloaded = [row for row in outputs if row["status"] == "downloaded"]
    print(f"{len(downloaded)} / {len(outputs)} integrated H I maps downloaded")
    print(f"{sum(row['bytes'] for row in downloaded)} bytes stored")
    print(f"{len(outputs) - len(downloaded)} unavailable maps, see manifest.csv")
    if not downloaded:
        raise RuntimeError("No integrated-intensity maps retrieved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("frame", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--expected", type=int, default=350)
    args = parser.parse_args()
    main(args.frame, args.destination, args.expected)
