"""Measure angular support of moment-zero images before optical modelling."""
import argparse
from collections import Counter
import csv
import hashlib
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_area
from scipy.ndimage import label
from scipy.spatial import ConvexHull, QhullError
from scipy.spatial.distance import pdist

REST_HZ = 1420405751.77
# Meyer et al. 2017, equation (82), pure H I (no helium factor).
SIGMA_COEFFICIENT = 2.12


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def diameter(points):
    """Largest separation of pixel centres; a projected image diagnostic."""
    if len(points) < 2:
        return 0.0
    if len(points) == 2:
        return float(np.linalg.norm(points[0] - points[1]))
    try:
        hull = ConvexHull(points)
        return float(pdist(points[hull.vertices]).max())
    except QhullError:
        # Collinear pixels occupy the extrema of one principal axis.
        _, _, vectors = np.linalg.svd(points - points.mean(axis=0), full_matrices=False)
        return float(np.ptp(points @ vectors[0]))


def audit(source, manifest, calibration, maps):
    path = maps / manifest["file"]
    if path.stat().st_size != int(manifest["bytes"]):
        raise ValueError(f"Byte count differs for {path.name}")
    if hashlib.sha256(path.read_bytes()).hexdigest() != manifest["sha256"]:
        raise ValueError(f"Checksum differs for {path.name}")
    image, header = fits.getdata(path, header=True)
    image = np.asarray(image.squeeze(), dtype=float)
    if image.ndim != 2 or header.get("BUNIT", "").lower().replace(" ", "") != "jy/beam*hz":
        raise ValueError(f"Unsupported image or brightness unit in {path.name}")
    wcs = WCS(header).celestial
    if wcs.pixel_n_dim != 2:
        raise ValueError(f"Invalid celestial WCS in {path.name}")
    beam_major, beam_minor = (float(header[k]) * 3600.0 for k in ("BMAJ", "BMIN"))
    beam_pa = float(header["BPA"])
    beam_area = np.pi / (4 * np.log(2)) * beam_major * beam_minor
    pixel_area = abs(proj_plane_pixel_area(wcs)) * 3600.0**2
    if not (0 < beam_minor <= beam_major and pixel_area > 0):
        raise ValueError(f"Invalid beam or pixel area in {path.name}")
    frequency = float(calibration["freq"])
    redshift = REST_HZ / frequency - 1.0
    raw_flux = float(calibration["f_sum"])
    corrected_flux = float(calibration["f_sum_corr"])
    if not (0 < frequency < 1.5e9 and -0.01 < redshift < 0.15 and raw_flux > 0 and corrected_flux > 0):
        raise ValueError(f"Invalid flux calibration for {source['name']}")
    normalization = corrected_flux / raw_flux
    map_flux = np.nansum(image) * pixel_area / beam_area
    positive = np.isfinite(image) & (image > 0)
    partition, number = label(positive)
    if number == 0:
        raise ValueError(f"No connected positive emission in {path.name}")
    weights = np.bincount(partition[positive], weights=image[positive])
    weights[0] = 0.0
    component = partition == weights.argmax()
    y, x = np.where(component)
    centre = SkyCoord(float(source["ra"]) * u.deg, float(source["dec"]) * u.deg)
    sky = wcs.pixel_to_world(x, y).transform_to(centre.skyoffset_frame())
    points = np.column_stack((sky.lon.arcsec, sky.lat.arcsec))
    emission = image[component]
    centroid = np.average(points, axis=0, weights=emission)
    centred = points - centroid
    eigenvalues = np.linalg.eigvalsh((centred.T * emission) @ centred / emission.sum())
    q_hi = np.sqrt(max(eigenvalues[0], 0.0) / eigenvalues[1]) if eigenvalues[1] > 0 else 0.0
    # A few trial inclinations quantify how observed isophotal support changes.
    surface = SIGMA_COEFFICIENT * (1 + redshift)**4 * emission / beam_area
    def support(correction, inclination):
        mask = surface * correction * np.cos(np.deg2rad(inclination)) >= 1.0
        return diameter(points[mask]) / beam_major

    return dict(
        beam_major_arcsec=beam_major, beam_minor_arcsec=beam_minor, beam_pa=beam_pa,
        pixel_area_arcsec2=pixel_area, redshift=redshift,
        hi_q_moment=q_hi, centroid_offset_arcsec=float(np.linalg.norm(centroid)),
        main_positive_flux_fraction=weights.max() / weights.sum(),
        measured_flux_jyhz=map_flux, catalogue_flux_jyhz=raw_flux,
        map_catalogue_flux_ratio=map_flux / raw_flux, calibration_scale=normalization,
        calibration_stat_fraction=float(calibration["err_f_sum_corr"]) / corrected_flux,
        mask_span_beams=diameter(points) / beam_major,
        raw_span_i35_beams=support(1.0, 35.0), raw_span_i75_beams=support(1.0, 75.0),
        corrected_span_i0_beams=support(normalization, 0.0),
        corrected_span_i35_beams=support(normalization, 35.0),
        corrected_span_i75_beams=support(normalization, 75.0),
        peak_corrected_projected_sigma=float(surface.max() * normalization),
    )


def main(frame, flux, manifest, maps, expected):
    sources = [r for r in read_csv(frame) if r["disposition"] == "review_imaging"]
    calibration = {(r["name"], r["team_release"]): r for r in read_csv(flux)}
    images = {(r["name"], r["team_release"]): r for r in read_csv(manifest)}
    keys = {(r["name"], r["team_release"]) for r in sources}
    if len(keys) != expected or set(images) != keys or not keys <= set(calibration):
        raise ValueError("Image, calibration and candidate identities do not match")
    results = []
    for source in sources:
        key = (source["name"], source["team_release"])
        image = images[key]
        row = dict(name=key[0], team_release=key[1], ra=source["ra"], dec=source["dec"],
                   status=image["status"], detail=image["detail"])
        if image["status"] == "downloaded":
            try:
                row.update(audit(source, image, calibration[key], maps))
                row["status"] = "measured"
            except (ValueError, OSError, KeyError) as error:
                row.update(status="audit_failed", detail=str(error))
        results.append(row)
    fields = list(dict.fromkeys(key for row in results for key in row))
    with Path("map_audit.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    measured = [row for row in results if row["status"] == "measured"]
    print(dict(Counter(row["status"] for row in results)))
    for key in ("mask_span_beams", "raw_span_i35_beams", "corrected_span_i0_beams",
                "corrected_span_i35_beams", "corrected_span_i75_beams"):
        print(key, sum(row[key] >= 6 for row in measured), "/", len(measured), "projected diagnostic >= 6")
    if measured:
        scales = [row["calibration_scale"] for row in measured]
        ratios = [row["map_catalogue_flux_ratio"] for row in measured]
        print("Flux calibration scale range", min(scales), max(scales))
        print("Map/catalogue flux ratio range", min(ratios), max(ratios))
    else:
        raise RuntimeError("No integrated-intensity maps measured")
    print("No galaxy has been assigned final eligibility by this diagnostic.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("frame", "flux", "manifest", "maps"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--expected", type=int, default=350)
    args = parser.parse_args()
    main(args.frame, args.flux, args.manifest, args.maps, args.expected)
