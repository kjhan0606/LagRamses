"""Retrieve two-dimensional channel-count maps for HI moment-zero noise."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import unquote, urlparse

from rar_paper2_wallaby_maps import download, read_csv, write_csv, TOTAL_LIMIT
from rar_wallaby_mom0_fetch import LIMIT, maps


def locate_channel(source):
    result = dict(name=source["name"], id=source["id"], team_release=source["team_release"],
                  plane=source["plane"], url="", file="", bytes=0, sha256="",
                  status="unavailable", detail="")
    try:
        links = maps(source["plane"], suffix="_chan.fits")
        if len(links) != 1:
            raise ValueError(f"Expected one two-dimensional channel-count product, found {len(links)}")
        link, = links
        url = link["access_url"]
        parts = urlparse(url)
        filename = Path(unquote(parts.path)).name
        expected = source["file"].replace("_mom0.fits", "_chan.fits")
        if parts.scheme != "https" or not parts.hostname.endswith(".canfar.net") or filename != expected:
            raise ValueError("Unexpected release-specific channel-count product URL")
        size = int(link["content_length"])
        if not 0 < size <= LIMIT:
            raise ValueError("Channel-count file exceeds per-file limit")
        result.update(url=url, file=filename, bytes=size, status="located")
    except (ValueError, OSError) as error:
        result["detail"] = str(error)
    return result


def main(parent, destination, expected=350):
    sources = read_csv(parent)
    if (len(sources) != expected or len({row["name"] for row in sources}) != expected
            or any(source["status"] != "downloaded" or not source["file"].endswith("_mom0.fits")
                   for source in sources)):
        raise ValueError("Expected all registered moment-zero images from completed parent")
    with ThreadPoolExecutor(max_workers=2) as workers:
        rows = list(workers.map(locate_channel, sources))
        write_csv(Path("located.csv"), rows)
        if sum(row["bytes"] for row in rows) > TOTAL_LIMIT:
            raise ValueError("Channel-count requests exceed the aggregate cap")
        destination.mkdir()
        result = list(workers.map(lambda row: download(row, destination), rows))
    write_csv(Path("manifest.csv"), result)
    successful = [row for row in result if row["status"] == "downloaded"]
    print(f"{len(successful)} / {len(sources)} two-dimensional selected-channel-count maps downloaded")
    print(f"{sum(row['bytes'] for row in successful)} bytes stored")
    if not successful:
        raise RuntimeError("No noise products retrieved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--expected", type=int, choices=(55,350), default=350)
    main(**vars(parser.parse_args()))
