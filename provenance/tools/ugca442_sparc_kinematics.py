"""Check UGCA 442's preselected SPARC triplet and published H I beam widths."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from ngc2403_radial_contrast import contrast_weights
from sparc_baryon_feature_screen import strongest_baryon_contrast


def measure(sparc):
    mass_table = sparc / "MassModels_Lelli2016c.mrt"
    catalogue = sparc / "SPARC_Lelli2016c.mrt"
    row, = [line.split() for line in catalogue.read_text().splitlines()
            if line.lstrip().startswith("UGCA442 ")]
    distance_mpc, inclination_deg = float(row[2]), float(row[5])
    rows = np.array([line.split()[1:8] for line in mass_table.read_text().splitlines()
                     if line.startswith("UGCA442 ")], dtype=float)
    distance, radius, speed, error, gas, disc, bulge = rows.T
    np.testing.assert_array_equal(distance, np.full_like(distance, distance_mpc))
    selection = strongest_baryon_contrast(rows[:, [1, 4, 5, 6]])
    triplets, weights = contrast_weights(np.log10(radius), selection["stride"])
    match, = np.flatnonzero(radius[triplets[:, 1]] == selection["r_center_kpc"])
    rings, weights = triplets[match], weights[match]
    radius, speed, error = radius[rings], speed[rings], error[rings]
    sky_arcsec = np.rad2deg(np.arctan(radius / (1000 * distance_mpc))) * 3600

    def contrast(velocity):
        return float(weights @ (2 * np.log10(velocity) - np.log10(radius)))

    observed = contrast(speed)
    error_terms = weights * (2 * error / (np.log(10) * speed))
    sign = np.sign(weights)
    inclination = np.deg2rad(inclination_deg)
    inclination_changes = np.deg2rad(np.array([-1, 1]) * float(row[6]))

    beams = []
    setups = (
        ("Cote 2000 Table 2", 40, 40, 0, 228, inclination_deg),
        ("LVHIS, Cote kinematic geometry", 80.4, 46.5, 2.72, 228, inclination_deg),
        ("LVHIS, H I isophote geometry", 80.4, 46.5, 2.72, 43, 67),
    )
    for source, major, minor, beam_pa, disc_pa, disc_i in setups:
        angle = np.deg2rad(disc_pa - beam_pa)
        x = np.hypot(major * np.cos(angle), minor * np.sin(angle))
        y = np.hypot(major * np.sin(angle), minor * np.cos(angle))
        disc_plane = np.array([x, y / np.cos(np.deg2rad(disc_i))])
        beams.append({
            "source": source,
            "disc_pa_deg": disc_pa,
            "disc_inclination_deg": disc_i,
            "sky_fwhm_along_disc_axes_arcsec": [float(x), float(y)],
            "disc_plane_fwhm_along_disc_axes_kpc": (
                1000 * distance_mpc * np.deg2rad(disc_plane / 3600)
            ).tolist(),
            "gap_in_projected_major_axis_fwhm": (np.diff(sky_arcsec) / x).tolist(),
        })
    return {
        "input_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in (mass_table, catalogue)},
        "galaxy": "UGCA442",
        "sparc_kinematic_reference": row[18],
        "distance_mpc": distance_mpc,
        "radius_kpc": radius.tolist(),
        "radius_arcsec": sky_arcsec.tolist(),
        "speed_km_s": speed.tolist(),
        "speed_error_km_s": error.tolist(),
        "weights": weights.tolist(),
        "selection": selection,
        "observed_contrast_dex": observed,
        "diagonal_sigma_dex": float(np.linalg.norm(error_terms)),
        "one_error_bar_per_ring_envelope_dex": [
            contrast(speed - sign * error), contrast(speed + sign * error),
        ],
        "central_inclination_only_change_dex_at_minus_plus_catalogue_error": (
            2 * np.log10(np.sin(inclination) / np.sin(inclination + inclination_changes))
        ).tolist(),
        "lvhis_1_msun_pc2_hi_radius_arcsec": 204,
        "beams": beams,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sparc_directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = measure(args.sparc_directory)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
