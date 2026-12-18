"""Screen labelled MHONGOOSE DR3 intensity maps without resolved velocities."""

import argparse
import csv
import hashlib
from itertools import product
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS

from eso444_mhongoose_hi import read_image
from rar_wallaby_mom0_geometry import ALTERNATE, RADII, beam_width, common_symmetric_rays, geometry, ray_support, read

KINDS = ("mom0_pb", "mask-2d", "primbeam")
HISTORY = {"J0008-34", "J0031-22", "J0310-39", "J0351-38"}


def open_registered_images(root, manifest, config="r05_t00"):
    images, headers = [], []
    for kind in KINDS:
        name = f"{config}_{kind}.fits"
        row = manifest[name]
        path = root / name
        if path.stat().st_size != int(row["bytes"]) or hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
            raise ValueError(f"Map does not match the registered input {path}")
        image, header = read_image(path)
        images.append(image)
        headers.append(header)
    wcs = WCS(headers[0]).celestial
    if any(array.shape != images[0].shape for array in images) or not all(
        wcs.wcs.compare(WCS(header).celestial.wcs) for header in headers[1:]
    ):
        raise ValueError(f"Unregistered FITS grids for {root.name}")
    if headers[0]["BUNIT"].strip() != "Jy/beam*m/s":
        raise ValueError(f"Unexpected moment-zero units for {root.name}")
    return (*images, headers[0], wcs)


def score_target(row, root, manifest, prior, photometry, photo_positions, *, scaled=False):
    key = row["id"]
    origin = SkyCoord(row["ra"], row["dec"], unit=(u.hourangle, u.deg), frame="icrs")
    nearest_prior = origin.separation(prior).arcsec.min()
    counterparts = np.flatnonzero(origin.separation(photo_positions).arcsec <= 120.)
    opt = photo_positions[counterparts[0]] if len(counterparts) == 1 else None
    image, mask, pb, hdr, wcs = open_registered_images(root / key, manifest)
    major, minor = [3600. * float(hdr[name]) for name in ("BMAJ", "BMIN")]
    angle = float(hdr["BPA"])
    if not np.isfinite([major, minor, angle]).all() or not 0 < minor <= major:
        raise ValueError(f"Invalid restoring beam for {key}")
    if not np.isfinite(mask).all() or np.any(mask < 0) or np.any(mask != np.floor(mask)):
        raise ValueError(f"Noninteger source labels for {key}")
    positive = (mask > 0) & np.isfinite(image) & (image > 0) & np.isfinite(pb) & (pb > 0)
    iy, ix = np.nonzero(positive)
    direction = wcs.pixel_to_world(ix, iy)
    separation = direction.separation(origin).arcsec
    labels = mask[iy, ix]
    label = labels[np.argmin(separation)]
    anchors = {"survey": origin}
    if opt is not None:
        anchors["S4G"] = opt
    support, q0, pa0, fraction = geometry(np.where(positive & (mask == label), image, 0), wcs, origin)
    y, x = np.nonzero(support)
    offsets = wcs.pixel_to_world(x, y).transform_to(origin.skyoffset_frame())
    east, north = np.average([offsets.lon.arcsec, offsets.lat.arcsec], axis=1, weights=image[support])
    anchors["HI_centroid"] = SkyCoord(east*u.arcsec, north*u.arcsec, frame=origin.skyoffset_frame()).icrs
    distance_hi = float(separation.min())
    matched_opt_label = opt is None or labels[np.argmin(direction.separation(opt))] == label
    triples = (RADII,) + ALTERNATE
    if scaled:
        # Use the worst projected beam before evaluating any trial coverage.
        width = max(float(beam_width(major, minor, angle, (pa0+dp)%180, min(q0+dq,1.))[0].max())
                    for dq, dp in product((-.05, 0., .05), (-5., 0., 5.)))
        gap = max(32, 8 * int(np.ceil(2 * width / 8)))
        triples = tuple(40. + gap*np.arange(n) for n in range(3, 6))
    radii = np.unique(np.concatenate(triples))
    all_cases = [[] for _ in triples]
    for (name, centre), dq, dpa in product(anchors.items(), (-0.05, 0., 0.05), (-5., 0., 5.)):
        q, pa = min(q0 + dq, 1.), (pa0 + dpa) % 180.
        if q <= 0:
            raise ValueError(f"Invalid axis ratio at a registered geometry for {key}")
        widths, _ = beam_width(major, minor, angle, pa, q)
        covered = ray_support(support, wcs, centre, q, pa, radii)
        for triple, cases in zip(triples, all_cases, strict=True):
            common = covered[np.searchsorted(radii, triple)].all(axis=0)
            cases.append(dict(
                id=key, centre=name, middle=int(triple[1]), dq=dq, dpa=dpa,
                support_all_rings="".join(str(int(value)) for value in common),
                max_ray_fwhm_arcsec=float(widths.max()),
            ))
    summaries = []
    for triple, cases in zip(triples, all_cases, strict=True):
        common = common_symmetric_rays(cases)
        max_beam = max(entry["max_ray_fwhm_arcsec"] for entry in cases)
        coverage_pass = 2*max_beam <= triple[1]-triple[0] and bool(common[5]) and common.sum() >= 7
        independent = nearest_prior > 120. and key not in HISTORY
        eligible = coverage_pass and opt is not None and independent and matched_opt_label and distance_hi <= major
        summaries.append(dict(
            id=key, galaxy=row["galaxy"], middle=int(triple[1]), q=q0, pa_deg=pa0,
            source=int(label), beam_major_arcsec=major, source_match_arcsec=distance_hi,
            positive_component_flux_fraction=float(fraction),
            s4g=photometry[counterparts[0]]["object"] if opt is not None else "",
            counterpart_count=len(counterparts), same_optical_source=int(matched_opt_label),
            prior_separation_arcsec=float(nearest_prior), prior_development=int(key in HISTORY),
            max_ray_fwhm_arcsec=max_beam, common_pairs=int(common.sum()), major_axis=int(common[5]),
            coverage_pass=int(coverage_pass), independent_imaging_candidate=int(eligible),
        ))
        if scaled:
            np.testing.assert_allclose(width, max_beam, rtol=1e-12)
            extra = dict(count=len(triple), spacing_arcsec=gap, outer_arcsec=int(triple[-1]),
                         spacing_kpc=gap*float(row["distance_mpc"])*1000*u.arcsec.to(u.rad))
            summaries[-1].update(extra)
            for case in cases:
                case.update(extra)
    return summaries, [case for group in all_cases for case in group]


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("input_dir", "manifest", "targets", "prior", "photometry"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--scaled", action="store_true")
    args = cli.parse_args()
    manifest = read(args.manifest)
    targets = read(args.targets)
    if len(manifest) != 3 * len(targets) or {m["id"] for m in manifest} != {t["id"] for t in targets}:
        raise ValueError("Incomplete deep-release map manifest")
    previous = read(args.prior)
    previous_positions = SkyCoord([float(row["ra_deg"]) for row in previous],
                                  [float(row["dec_deg"]) for row in previous], unit="deg")
    photo = read(args.photometry)
    positions = SkyCoord([float(row["ra"]) for row in photo], [float(row["dec"]) for row in photo], unit="deg")
    overview, detail = [], []
    for target in targets:
        registered = {m["fits_name"]: m for m in manifest if m["id"] == target["id"]}
        summary, cases = score_target(target, args.input_dir, registered, previous_positions, photo, positions, scaled=args.scaled)
        overview.extend(summary)
        detail.extend(cases)
    for name, rows in (("summary.csv", overview), ("geometry.csv", detail)):
        with Path(name).open("x", newline="") as stream:
            writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
