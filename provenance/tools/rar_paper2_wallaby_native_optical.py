"""Retrieve native optical coadds and calibration assets for visual-review priorities."""
import argparse
import csv
import hashlib
import io
import math
from pathlib import Path
import re
import time
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen

from astropy.io import fits

VIEWER = "https://www.legacysurvey.org/viewer/fits-cutout"
PORTAL = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/coadd"
PIXEL = 0.262
TOTAL_LIMIT = 2 * 1024**3
NATIVE_LIMIT = 180 * 1024**2
ANCILLARY_LIMIT = 12 * 1024**2


class RateLimited(Exception):
    """Stop requests after an archive asks the client to slow down."""


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def get_payload(url, limit):
    if limit <= 0:
        raise ValueError("Total data budget exhausted")
    try:
        with urlopen(url, timeout=150) as response:
            declared = response.headers.get("Content-Length")
            if declared and int(declared) > limit:
                raise ValueError("Archive product exceeds byte limit")
            data = response.read(limit + 1)
    except HTTPError as error:
        if error.code == 429:
            raise RateLimited(f"HTTP 429; Retry-After {error.headers.get('Retry-After', 'unspecified')}") from error
        raise
    if len(data) > limit or not data.startswith(b"SIMPLE  ="):
        raise ValueError("Invalid or oversized FITS product")
    return data


def inspect_native(payload):
    """Validate native image/inverse-variance pairs and identify source bricks."""
    pairs = {}
    with fits.open(io.BytesIO(payload), lazy_load_hdus=False) as hdus:
        for hdu in hdus[1:]:
            header = hdu.header
            brick = header.get("BRICK", "").strip()
            band = header.get("BAND", "").strip()
            kind = header.get("IMAGETYP", "").strip()
            if not re.fullmatch(r"[0-9]{4}[pm][0-9]{3}", brick):
                raise ValueError("Unexpected native coadd brick name")
            if header.get("VERSION", "").strip() != "DR10" or band not in "grz" or kind not in ("image", "invvar"):
                raise ValueError("Unexpected release, filter or image type")
            if not math.isclose(abs(float(header["CD1_1"])) * 3600, PIXEL, rel_tol=1e-4):
                raise ValueError("Unexpected native-pixel scale")
            key = (brick, band, header["BRICK_X0"], header["BRICK_Y0"], header["NAXIS1"], header["NAXIS2"])
            if kind in pairs.setdefault(key, set()):
                raise ValueError("Duplicate image or inverse-variance extension")
            pairs[key].add(kind)
    if not pairs or set(key[1] for key in pairs) != set("grz") or any(kinds != {"image", "invvar"} for kinds in pairs.values()):
        raise ValueError("Missing matched native image and inverse-variance extensions")
    return sorted({key[0] for key in pairs}), len(pairs)


def native(source, out, remaining, native_limit):
    beam = float(source["beam_major_arcsec"])
    span = float(source["mask_span_beams"]) * beam
    size = max(512, math.ceil((span + 3 * beam) / PIXEL / 32) * 32)
    url = VIEWER + "?" + urlencode(dict(ra=source["ra"], dec=source["dec"], layer="ls-dr10",
                                         bands="grz", pixscale=PIXEL, size=size, subimage=1))
    filename = source["name"].replace(" ", "_") + "_native_grz.fits"
    payload = get_payload(url, min(native_limit, remaining))
    bricks, pairs = inspect_native(payload)
    with (out / filename).open("xb") as stream:
        stream.write(payload)
    return dict(name=source["name"], team_release=source["team_release"], size_pixels=size,
                url=url, file=filename, bytes=len(payload), sha256=hashlib.sha256(payload).hexdigest(),
                bricks=" ".join(bricks), image_ivar_pairs=pairs, status="downloaded", detail="")


def ancillary_file(brick, product, out, remaining):
    filename = f"legacysurvey-{brick}-{product}.fits.fz"
    url = f"{PORTAL}/{brick[:3]}/{brick}/{filename}"
    payload = get_payload(url, min(ANCILLARY_LIMIT, remaining))
    with fits.open(io.BytesIO(payload), lazy_load_hdus=False) as hdus:
        if len(hdus) < 2 and hdus[0].header.get("NAXIS", 0) < 2:
            raise ValueError("Ancillary image has no data extension")
    with (out / filename).open("xb") as stream:
        stream.write(payload)
    return dict(brick=brick, product=product, url=url, file=filename, bytes=len(payload),
                sha256=hashlib.sha256(payload).hexdigest(), status="downloaded", detail="")


def main(audit, review, out, expected, native_limit_mib):
    audit_rows = {r["name"]: r for r in read(audit)}
    chosen = [r["name"] for r in read(review) if r["review_priority"] == "native"]
    if len(chosen) != expected or len(set(chosen)) != expected:
        raise ValueError("Visual-review acquisition list changed")
    native_limit = native_limit_mib * 1024**2
    if not NATIVE_LIMIT <= native_limit <= TOTAL_LIMIT:
        raise ValueError("Invalid per-image byte limit")
    out.mkdir()
    native_dir = out / "native"
    ancillary_dir = out / "ancillary"
    native_dir.mkdir()
    ancillary_dir.mkdir()
    total = 0
    limited = False
    rows = []
    for name in chosen:
        source = audit_rows[name]
        row = dict(name=name, team_release=source["team_release"], size_pixels="", url="", file="",
                   bytes=0, sha256="", bricks="", image_ivar_pairs=0, status="unavailable", detail="")
        if limited:
            row.update(status="not_attempted_rate_limit", detail="Previous request received HTTP 429")
        else:
            try:
                row.update(native(source, native_dir, TOTAL_LIMIT - total, native_limit))
                total += row["bytes"]
            except RateLimited as error:
                row.update(status="rate_limited", detail=str(error))
                limited = True
            except (ValueError, OSError, KeyError) as error:
                row["detail"] = str(error)
            if not limited:
                time.sleep(8)
        rows.append(row)
    write(Path("native_manifest.csv"), rows)
    brick_names = sorted({brick for row in rows for brick in row["bricks"].split()})
    anc = []
    # The portal hosts separate ancillary products. Requests remain sequential.
    portal_limited = False
    for brick in brick_names:
        for product in ("maskbits", "psfsize-g", "psfsize-r", "psfsize-z"):
            row = dict(brick=brick, product=product, url="", file="", bytes=0, sha256="",
                       status="unavailable", detail="")
            if portal_limited:
                row.update(status="not_attempted_rate_limit", detail="Previous portal request received HTTP 429")
            else:
                try:
                    row.update(ancillary_file(brick, product, ancillary_dir, TOTAL_LIMIT - total))
                    total += row["bytes"]
                except RateLimited as error:
                    row.update(status="rate_limited", detail=str(error))
                    portal_limited = True
                except (ValueError, OSError, KeyError) as error:
                    row["detail"] = str(error)
                if not portal_limited:
                    time.sleep(1)
            anc.append(row)
    if anc:
        write(Path("ancillary_manifest.csv"), anc)
    else:
        Path("ancillary_manifest.csv").write_text("brick,product,url,file,bytes,sha256,status,detail\n")
    downloaded = sum(row["status"] == "downloaded" for row in rows)
    print(f"Native grz image and inverse-variance cutouts: {downloaded} / {len(chosen)}")
    print(f"Ancillary mask and PSF size assets: {sum(row['status'] == 'downloaded' for row in anc)} / {len(anc)}")
    print(f"Total data {total} bytes, storage limit {TOTAL_LIMIT} bytes")
    if downloaded == 0:
        raise RuntimeError("No native optical cutouts were retrieved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("audit", "review", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--expected", type=int, required=True)
    parser.add_argument("--native-limit-mib", type=int, default=NATIVE_LIMIT // (1024**2))
    main(**vars(parser.parse_args()))
