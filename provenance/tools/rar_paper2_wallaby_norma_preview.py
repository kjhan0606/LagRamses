"""Review Norma counterpart coverage using the DECaPS2 colour HiPS."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import time
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from mocpy import MOC
from PIL import Image

SERVICE = "https://alasky.cds.unistra.fr/hips-image-services/hips2fits"
SIZE = 512
MAX_BYTES = 2 * 1024**2


def main(frame, footprint, destination):
    with frame.open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if r["team_release"] == "Norma TR1"]
    priority = [r for r in rows if float(r["corrected_span_i0_beams"]) >= 6]
    if len(rows) != 111 or len(priority) != 33:
        raise ValueError("Registered Norma imaging population changed")
    sky = SkyCoord([float(r["ra"]) for r in rows] * u.deg,
                   [float(r["dec"]) for r in rows] * u.deg, frame="icrs")
    moc = MOC.from_fits(footprint)
    covered = moc.contains_skycoords(sky)
    destination.mkdir()
    limited = False
    results = []
    for i, source in enumerate(rows):
        beam = float(source["beam_major_arcsec"])
        fov = max(180, float(source["mask_span_beams"]) * beam + 4 * beam) / 3600.0
        url = SERVICE + "?" + urlencode(dict(hips="CDS/P/DECaPS/DR2/color", width=SIZE, height=SIZE,
                                              projection="TAN", coordsys="icrs", fov=f"{fov:.8f}",
                                              ra=source["ra"], dec=source["dec"], format="jpg"))
        row = dict(name=source["name"], ra=source["ra"], dec=source["dec"],
                   galactic_l=sky[i].galactic.l.deg, galactic_b=sky[i].galactic.b.deg,
                   colour_moc_centre=int(covered[i]), priority=int(source in priority),
                   fov_deg=fov, url=url, file="", bytes=0, sha256="", status="not_requested", detail="")
        if not covered[i]:
            row["status"] = "outside_colour_moc"
        elif source in priority:
            if limited:
                row.update(status="not_attempted_rate_limit", detail="Previous service request received HTTP 429")
            else:
                try:
                    with urlopen(url, timeout=60) as response:
                        data = response.read(MAX_BYTES + 1)
                    if len(data) > MAX_BYTES or not data.startswith(b"\xff\xd8"):
                        raise ValueError("Unexpected image format or storage")
                    with Image.open(io.BytesIO(data)) as image:
                        if image.size != (SIZE, SIZE) or not np.any(np.asarray(image)):
                            raise ValueError("Empty or invalid colour preview")
                    filename = source["name"].replace(" ", "_") + "_DECaPS2.jpg"
                    with (destination / filename).open("xb") as stream:
                        stream.write(data)
                    row.update(file=filename, bytes=len(data), sha256=hashlib.sha256(data).hexdigest(), status="downloaded")
                except HTTPError as error:
                    limited = error.code == 429
                    row.update(status="rate_limited" if limited else "unavailable", detail=str(error))
                except (OSError, ValueError) as error:
                    row.update(status="unavailable", detail=str(error))
                if not limited:
                    time.sleep(5)
        results.append(row)
    with Path("norma_manifest.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    selected = [row for row in results if row["priority"]]
    downloaded = [row for row in selected if row["status"] == "downloaded"]
    print(f"DECaPS2 colour coverage: {sum(covered)} / {len(rows)} Norma candidates")
    print(f"Priority sources in colour footprint: {sum(r['colour_moc_centre'] for r in selected)} / {len(selected)}")
    print(f"Colour previews downloaded: {len(downloaded)} / {len(selected)}")
    print(f"{sum(row['bytes'] for row in downloaded)} bytes stored")
    print("Colour previews alone do not establish valid stellar photometry.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("frame", "footprint", "destination"):
        parser.add_argument(arg, type=Path)
    main(**vars(parser.parse_args()))
