"""Audit approximate grz footprint membership for the imaging review frame."""
import argparse
from collections import Counter
import csv
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from mocpy import MOC


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def main(audit, previews, footprint):
    rows = read(audit)
    optical = {r["name"]: r for r in read(previews)}
    sky = SkyCoord([float(r["ra"]) for r in rows] * u.deg,
                   [float(r["dec"]) for r in rows] * u.deg, frame="icrs")
    if len(rows) != 350 or len(optical) != 100:
        raise ValueError("Registered imaging-review population changed")
    # Centre plus eight direction samples at the projected H I half-span.
    radii = np.array([0.5 * float(r["mask_span_beams"]) * float(r["beam_major_arcsec"])
                      for r in rows]) * u.arcsec
    offsets = sky[:, None].directional_offset_by(np.arange(8)[None, :] * 45 * u.deg, radii[:, None])
    bands = {}
    for band in "grz":
        moc = MOC.from_fits(footprint / f"{band}.fits")
        central = moc.contains_skycoords(sky)
        around = moc.contains_skycoords(offsets).sum(axis=1)
        bands[band] = (central, around)
        print(f"{band}: MOC max order {moc.max_order}, sky fraction {moc.sky_fraction:.4f}")
    results = []
    for i, source in enumerate(rows):
        preview = optical.get(source["name"], {})
        result = dict(name=source["name"], team_release=source["team_release"],
                      ra=source["ra"], dec=source["dec"],
                      priority=int(float(source["corrected_span_i0_beams"]) >= 6),
                      optical_status=preview.get("status", "not_requested"),
                      optical_detail=preview.get("detail", ""),
                      hi_halfspan_arcsec=radii[i].value)
        for band, (central, around) in bands.items():
            result[f"{band}_centre"] = int(central[i])
            result[f"{band}_ring8"] = int(around[i])
        result["all_grz_centre"] = int(all(result[f"{band}_centre"] for band in "grz"))
        result["all_grz_ring8"] = int(all(result[f"{band}_ring8"] == 8 for band in "grz"))
        results.append(result)
    with Path("footprint.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print("Field and centre membership (all candidates)", dict(Counter((r["team_release"], r["all_grz_centre"]) for r in results)))
    priority = [r for r in results if r["priority"]]
    print("Priority centre coverage and retrieval status", dict(Counter((r["team_release"], r["all_grz_centre"], r["optical_status"]) for r in priority)))
    print("Priority ring sample coverage", dict(Counter(r["all_grz_ring8"] for r in priority)))
    print("HiPS coverage is approximate. No final galaxy eligibility is assigned.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("audit", "previews", "footprint"):
        parser.add_argument(arg, type=Path)
    main(**vars(parser.parse_args()))
