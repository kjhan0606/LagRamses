"""Retrieve one fixed optical image and mask per band for all 17 non-DR10 priority positions."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlparse
from urllib.request import urlopen

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np


BANDS = "gz"
PER_FILE = 8 * 1024**2
TOTAL = 192 * 1024**2
def select(path):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    selected = []
    for band in BANDS:
        candidates = []
        for row in rows:
            try:
                width = float(row["mean_fwhm"])
                exposure = float(row["exptime"])
            except ValueError:
                continue
            if (row["band"] == band and row["image_type"] == "main" and exposure >= 90
                    and math.isfinite(width) and width > 0):
                candidates.append(row)
        if not candidates:
            raise ValueError(f"No suitable metadata for filter {band}")
        selected.append(min(candidates, key=lambda x: (float(x["mean_fwhm"]), x["unique_image_id"])))
    return selected


def download(url, remaining):
    if urlparse(url).hostname != "api.skymapper.nci.org.au" or remaining <= 0:
        raise ValueError("Invalid archive host or exhausted download budget")
    limit = min(PER_FILE, remaining)
    with urlopen(url, timeout=90) as response:
        if urlparse(response.geturl()).hostname != "api.skymapper.nci.org.au":
            raise ValueError("Unexpected redirect host")
        length = response.headers.get("Content-Length")
        if length and int(length) > limit:
            raise ValueError("Image exceeds allowed file size")
        data = response.read(limit + 1)
    if len(data) > limit or not data.startswith(b"SIMPLE  ="):
        raise ValueError("Invalid or oversized FITS response")
    return data


def inspect(image_bytes, mask_bytes):
    with fits.open(io.BytesIO(image_bytes), memmap=False) as image, fits.open(io.BytesIO(mask_bytes), memmap=False) as mask:
        image_hdu = next(h for h in image if h.data is not None and h.data.ndim == 2)
        mask_hdu = next(h for h in mask if h.data is not None and h.data.ndim == 2)
        data, flags = np.asarray(image_hdu.data), np.asarray(mask_hdu.data)
        if data.shape != flags.shape or not np.issubdtype(flags.dtype, np.integer):
            raise ValueError("Image and mask shapes or mask type differ")
        if not np.any(flags == 0) or np.any((flags == 0) & ~np.isfinite(data)):
            raise ValueError("No usable pixels or nonfinite unmasked pixels")
        a, b = WCS(image_hdu.header).celestial, WCS(mask_hdu.header).celestial
        if not a.has_celestial or not b.has_celestial:
            raise ValueError("Missing celestial WCS")
        x = np.array([0, data.shape[1] - 1, (data.shape[1] - 1) / 2])
        y = np.array([0, data.shape[0] - 1, (data.shape[0] - 1) / 2])
        ra, dec = a.pixel_to_world_values(x, y)
        rb, db = b.pixel_to_world_values(x, y)
        sep = np.hypot(((ra-rb+180) % 360-180)*np.cos(np.deg2rad(dec)), dec-db)*3600
        if not np.isfinite(sep).all() or max(sep) > 0.05:
            raise ValueError("Image and mask WCS disagree")
        zp = float(image_hdu.header["ZPAPPROX"])
        if not math.isfinite(zp):
            raise ValueError("Missing finite approximate zeropoint")
        return dict(shape=list(data.shape), masked_fraction=float(np.mean(flags != 0)),
                    wcs_max_difference_arcsec=float(max(sep)), zpapprox=zp,
                    bunit=str(image_hdu.header.get("BUNIT", "")))


def main():
    previous = json.loads(Path("inventory.json").read_text())
    with open("footprint.csv") as f:
        expected = [r["name"] for r in csv.DictReader(f) if r["primary_priority"]=="1" and r["dr10_centre"]=="0"]
    assert len(set(expected))==len(expected)==17
    assert [r["name"] for r in previous["results"][:-1]] == expected
    with open("audit.csv") as f:
        sizes = {r["name"]:float(r["beam_arcsec"])*(float(r["max_diameter"] or 0)+8)
                 for r in csv.DictReader(f) if r["dr10"]=="0"}
    assert set(sizes)==set(expected)
    out = Path("images")
    out.mkdir()
    results, total = [], 0
    limited = False
    for index, name in enumerate(expected):
        for row in select(Path(f"metadata_{index}.csv")):
            band = row["band"]
            width = .15 if sizes[name]>360 else .1
            for key in ("get_fits","get_mask"):
                assert row[key].endswith("&size=0.1,0.1")
                row[key]=row[key].split("&size=")[0]+f"&size={width},{width}"
            result = dict(name=name, band=band, image_id=row["unique_image_id"], url=row["get_fits"], width_deg=width, status="not_attempted" if limited else "unavailable")
            if not limited:
                try:
                    image = download(row["get_fits"], TOTAL-total)
                    total += len(image)
                    time.sleep(2)
                    mask = download(row["get_mask"], TOTAL-total)
                    total += len(mask)
                    details = inspect(image, mask)
                    for kind, payload in (("image", image), ("mask", mask)):
                        file = out / f"candidate{index + 1}_{band}_{kind}.fits"
                        file.write_bytes(payload)
                        details[kind] = dict(file=str(file), bytes=len(payload), sha256=hashlib.sha256(payload).hexdigest())
                    result.update(status="downloaded", exposure_s=float(row["exptime"]),
                                  metadata_fwhm=float(row["mean_fwhm"]), **details)
                except HTTPError as error:
                    result.update(status="http_error", detail=error.code)
                    limited = error.code == 429
                except (URLError, TimeoutError, OSError, ValueError, KeyError, StopIteration) as error:
                    result.update(status="unavailable", detail=f"{type(error).__name__}: {error}")
                if not limited:
                    time.sleep(2)
            results.append(result)
            print(name,band,result["status"],flush=True)
    Path("images.json").write_text(json.dumps(dict(
        selection="One 90s-or-longer main-survey exposure with minimum positive metadata FWHM per target and band",
        results=results, bytes_downloaded=total,
        limitations="Optical images and masks only. No sky subtraction, stellar masses, kinematics or target acceptance."), indent=2) + "\n")


if __name__ == "__main__":
    main()
