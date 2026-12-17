"""Retrieve broad DR10 optical previews for H I imaging-review priorities."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

SERVICE = "https://www.legacysurvey.org/viewer/fits-cutout"
SIZE = 512
MAX_BYTES = 4 * 1024**2


def fetch(source, destination):
    name = source["name"]
    beam = float(source["beam_major_arcsec"])
    mask_span = float(source["mask_span_beams"]) * beam
    # The preview covers the H I extent with a margin. Its pixel scale is
    # for counterpart review; final photometry requires native coadds.
    scale = max(0.5, (mask_span + 4 * beam) / SIZE)
    params = dict(ra=source["ra"], dec=source["dec"], layer="ls-dr10",
                  bands="grz", size=SIZE, pixscale=f"{scale:.6f}")
    url = SERVICE + "?" + urlencode(params)
    filename = name.replace(" ", "_") + "_DR10_grz.fits"
    row = dict(name=name, team_release=source["team_release"], ra=source["ra"],
               dec=source["dec"], pixscale_arcsec=scale, url=url, file=filename,
               bytes=0, sha256="", status="unavailable", detail="",
               finite_fraction="", nonzero_fraction="")
    try:
        with urlopen(url, timeout=75) as response:
            payload = response.read(MAX_BYTES + 1)
        if len(payload) > MAX_BYTES or not payload.startswith(b"SIMPLE  ="):
            raise ValueError("Invalid or oversized optical preview")
        with fits.open(io.BytesIO(payload)) as hdus:
            hdu = hdus[0]
            image = hdu.data
            if image is None or image.shape != (3, SIZE, SIZE) or hdu.header.get("BANDS") != "grz":
                raise ValueError("Unexpected optical preview shape or filters")
            wcs = WCS(hdu.header).celestial
            x, y = wcs.world_to_pixel_values(float(source["ra"]), float(source["dec"]))
            if not (0 <= x < SIZE and 0 <= y < SIZE):
                raise ValueError("H I position is outside optical cutout")
            finite = np.isfinite(image)
            fractions = np.mean(finite, axis=(1, 2))
            nonzero = np.mean(finite & (image != 0), axis=(1, 2))
            row["finite_fraction"] = " ".join(f"{f:.6f}" for f in fractions)
            row["nonzero_fraction"] = " ".join(f"{f:.6f}" for f in nonzero)
            if np.any(nonzero == 0):
                raise ValueError("At least one optical band has no nonzero image pixels")
        with (destination / filename).open("xb") as stream:
            stream.write(payload)
        row.update(bytes=len(payload), sha256=hashlib.sha256(payload).hexdigest(), status="downloaded")
    except (ValueError, OSError, KeyError) as error:
        row["detail"] = str(error)
    return row


def main(audit_file, destination):
    with audit_file.open(newline="") as stream:
        audit = list(csv.DictReader(stream))
    priority = [r for r in audit if r["status"] == "measured" and
                float(r["corrected_span_i0_beams"]) >= 6]
    if len(audit) != 350 or len(priority) != 100:
        raise ValueError("Unexpected registered imaging-review population")
    destination.mkdir()
    with ThreadPoolExecutor(max_workers=3) as workers:
        rows = list(workers.map(lambda source: fetch(source, destination), priority))
    with Path("manifest.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    downloaded = [r for r in rows if r["status"] == "downloaded"]
    print(f"{len(downloaded)} / {len(priority)} optical previews downloaded")
    print(f"{sum(r['bytes'] for r in downloaded)} bytes stored")
    print("The remaining 250 H I candidates and unavailable previews remain under review.")
    if not downloaded:
        raise RuntimeError("No DR10 optical preview was retrieved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    main(args.audit, args.destination)
