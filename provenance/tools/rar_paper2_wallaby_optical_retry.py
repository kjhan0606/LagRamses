"""Retry only covered DR10 previews previously rate limited by the viewer."""
import argparse
import csv
from pathlib import Path
import time

from rar_paper2_wallaby_optical_preview import fetch


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def main(audit, footprint, preview_manifest, native_manifest, destination):
    sources = {row["name"]: row for row in read(audit)}
    prior = {row["name"]: row for row in read(preview_manifest)}
    retry = [row["name"] for row in read(footprint)
             if row["priority"] == "1" and row["all_grz_centre"] == "1"
             and row["optical_status"] == "unavailable" and "429" in row["optical_detail"]]
    if len(retry) != 13:
        raise ValueError("Expected 13 covered, rate-limited DR10 priorities")
    # A recent native request receiving HTTP 429 is a reason to defer this batch.
    native_limit = native_manifest.exists() and any(row["status"] == "rate_limited" for row in read(native_manifest))
    limited = native_limit
    destination.mkdir()
    outputs = []
    for name in retry:
        if limited:
            result = prior[name].copy()
            result.update(status="not_attempted_rate_limit", detail="A preceding viewer request was rate limited")
        else:
            result = fetch(sources[name], destination)
            limited = "429" in result["detail"]
            if not limited:
                time.sleep(12)
        outputs.append(result)
    with Path("manifest.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(outputs[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(outputs)
    downloaded = [row for row in outputs if row["status"] == "downloaded"]
    print(f"{len(downloaded)} / {len(retry)} previously rate-limited covered sources retrieved")
    print(f"{sum(row['bytes'] for row in downloaded)} bytes stored")
    print("Rate-limit stop", limited)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("audit", "footprint", "preview_manifest", "native_manifest", "destination"):
        parser.add_argument(arg, type=Path)
    main(**vars(parser.parse_args()))
