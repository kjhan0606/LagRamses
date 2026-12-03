"""Trace the ESO 444-G084 SPARC curve and compare its MeerKAT overlap."""

import argparse
import csv
from hashlib import file_digest
import json
from pathlib import Path
from zipfile import ZipFile

import fitz
import numpy as np

from ngc2403_radial_contrast import contrast_weights


COTE_PDF_SHA256 = "0f4302e567e25a7113e2e69094343f2fbaf1b5a4fc449dd0f81334e31bc9c1b1"
COTE_DISTANCE_MPC = 3.50
SPARC_DISTANCE_MPC = 4.83
MEERKAT_DISTANCE_MPC = 4.60


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def cote_curve(path):
    """Read Figure 2(c) from the publisher's frozen vector PDF, page 3041."""
    if digest(path) != COTE_PDF_SHA256:
        raise ValueError("Use the original Côté et al. publisher PDF for this calibration")
    with fitz.open(path) as document:
        paths = {drawing["seqno"]: drawing for drawing in document[14].get_drawings()}
    left, top, right, bottom = paths[125]["rect"]
    error_bars = paths[141]["items"]
    if len(error_bars) < 28:
        raise ValueError("Incomplete Côté upper and lower error bars")
    upper, lower = error_bars[:14:2], error_bars[14:28:2]
    rows = []
    for (upper_type, center, high), (lower_type, other_center, low) in zip(upper, lower):
        if not (upper_type == lower_type == "l" and center == other_center
                and center.x == high.x == low.x and top <= high.y < center.y < low.y <= bottom):
            raise ValueError("Unexpected Côté error-bar geometry")
        radius = 4 * (center.x - left) / (right - left)
        scale_y = 80 / (bottom - top)
        rows.append({
            "radius_kpc_at_3p50_mpc": radius,
            "radius_arcsec": np.rad2deg(radius / (COTE_DISTANCE_MPC * 1000)) * 3600,
            "circular_speed_km_s": (bottom - center.y) * scale_y,
            "upper_error_km_s": (center.y - high.y) * scale_y,
            "lower_error_km_s": (low.y - center.y) * scale_y,
        })
    return rows


def feature(radius, velocity, errors, projection=None):
    if projection is None:
        projection = np.eye(len(radius))
    sampled_speed = projection @ velocity
    log_radius = np.log10(radius)
    _, weights = contrast_weights(log_radius, 1)
    derivative = (2 * weights[0] / (np.log(10) * sampled_speed)) @ projection
    return {
        "contrast_dex": float(weights[0] @ (2 * np.log10(sampled_speed) - log_radius)),
        "propagated_diagonal_error_dex": float(np.linalg.norm(derivative * errors)),
    }


def comparison(cote, sparc, meerkat):
    if sparc.shape != (len(cote), 3):
        raise ValueError("Unexpected catalogue radii for the ESO 444-G084 audit")
    r_sparc, v_sparc, e_sparc = sparc.T
    r_cote = np.array([row["radius_kpc_at_3p50_mpc"] for row in cote])
    v_cote = np.array([row["circular_speed_km_s"] for row in cote])
    e_cote = np.array([[row["upper_error_km_s"], row["lower_error_km_s"]] for row in cote])
    np.testing.assert_allclose(r_cote * SPARC_DISTANCE_MPC / COTE_DISTANCE_MPC, r_sparc, rtol=0, atol=0.01)
    np.testing.assert_allclose(v_cote, v_sparc, rtol=0, atol=0.05)
    np.testing.assert_allclose(e_cote.mean(axis=1), e_sparc, rtol=0, atol=0.04)

    radius = r_sparc * MEERKAT_DISTANCE_MPC / SPARC_DISTANCE_MPC
    published = meerkat["radius_kpc_at_4p60_mpc"]
    if not np.all(np.isfinite(published)) or not np.all(np.diff(published) > 0):
        raise ValueError("Unexpected MeerKAT radius order or nonfinite entry")
    overlap = (radius >= published[0]) & (radius <= published[-1])
    r_common, v_old = radius[overlap], v_sparc[overlap]
    v_new = np.interp(r_common, published, meerkat["vc_km_s"])
    # This geometrical factor tests a uniform velocity scaling. It is
    # applied to the whole earlier curve only for the descriptive check.
    inclination_factor = float(np.sin(np.deg2rad(32)) / np.sin(np.deg2rad(49)))
    best_scale = float(np.dot(v_old, v_new) / np.dot(v_old, v_old))
    at_feature = [2, 4, 6]
    at_overlap = [2, 4, 5]
    overlap_triplet = radius[at_overlap]
    if not np.all(overlap[at_overlap]) or np.all(overlap[at_feature]):
        raise ValueError("Unexpected overlap of the fixed ESO 444-G084 feature radii")
    right = np.searchsorted(published, overlap_triplet)
    left = right - 1
    fraction = (overlap_triplet - published[left]) / (published[right] - published[left])
    projection = np.zeros((len(overlap_triplet), len(published)))
    projection[np.arange(len(left)), left] = 1 - fraction
    projection[np.arange(len(right)), right] = fraction
    return {
        "cote_sparc_max_abs_velocity_difference_km_s": float(np.max(abs(v_cote - v_sparc))),
        "cote_sparc_max_abs_radius_difference_at_4p83_mpc_kpc": float(
            np.max(abs(r_cote * SPARC_DISTANCE_MPC / COTE_DISTANCE_MPC - r_sparc))
        ),
        "distances_mpc": {"Cote2000": COTE_DISTANCE_MPC, "SPARC": SPARC_DISTANCE_MPC, "MeerKAT": MEERKAT_DISTANCE_MPC},
        "overlap_radius_kpc": r_common.tolist(),
        "nonoverlap_radius_kpc": radius[~overlap].tolist(),
        "sparc_circular_speed_km_s": v_old.tolist(),
        "meerkat_circular_speed_interpolated_km_s": v_new.tolist(),
        "sparc_minus_meerkat_km_s": (v_old - v_new).tolist(),
        "sin_inclination_scale": inclination_factor,
        "sin_scaled_sparc_minus_meerkat_km_s": (inclination_factor * v_old - v_new).tolist(),
        "uniform_scale_least_squares": best_scale,
        "best_scaled_sparc_minus_meerkat_km_s": (best_scale * v_old - v_new).tolist(),
        "feature_triplet_radius_kpc": radius[at_feature].tolist(),
        "full_triplet_sparc": feature(radius[at_feature], v_sparc[at_feature], e_sparc[at_feature]),
        "overlap_triplet_radius_kpc": overlap_triplet.tolist(),
        "overlap_triplet_sparc": feature(overlap_triplet, v_sparc[at_overlap], e_sparc[at_overlap]),
        "overlap_triplet_meerkat": feature(
            overlap_triplet, meerkat["vc_km_s"], meerkat["reported_error_km_s"], projection
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cote_pdf", type=Path)
    parser.add_argument("sparc_archive", type=Path)
    parser.add_argument("meerkat_table", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = cote_curve(args.cote_pdf)
    with ZipFile(args.sparc_archive) as archive, archive.open("ESO444-G084_rotmod.dat") as source:
        sparc = np.loadtxt(source, usecols=(0, 1, 2), ndmin=2)
    meerkat = np.genfromtxt(args.meerkat_table, names=True, delimiter=",")
    report = comparison(rows, sparc, meerkat) | {
        "input_sha256": {p.name: digest(p) for p in (args.cote_pdf, args.sparc_archive, args.meerkat_table)},
    }
    args.output.mkdir()
    with (args.output / "cote2000_fig2.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (args.output / "summary.json").open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
