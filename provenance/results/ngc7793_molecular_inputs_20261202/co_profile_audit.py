"""Read the published CO error bars and evaluate a conditional Newtonian force bound."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path

import fitz
import numpy as np
from scipy.special import ellipe, ellipk


HERE = Path(__file__).resolve().parent
MOLECULAR = HERE / "summary.json"
HALO = HERE.parent / "ngc7793_photometric_halo_20261203" / "summary.json"
FIGURE_SHA256 = "f28f491e53bfadf492ff7a22203b47a9981b8c7c28bb83d260c58d97f66ceea2"
G = 4.30091727003628e-6  # kpc (km/s)^2 / Msun


def sha256(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def co_error_bars(pdf, distance_mpc):
    if sha256(pdf) != FIGURE_SHA256:
        raise ValueError("Expected the archived version of the Lizée et al. PDF")
    with fitz.open(pdf) as document:
        page = document[42]
        if "Fig. B.16" not in page.get_text():
            raise ValueError("Could not identify the NGC 7793 figure")
        paths = page.get_drawings()
    # Major vector ticks in panel (a). The EPS text labels are paths.
    x_ticks = [94.34109, 143.19798, 192.05539, 240.91229, 289.76923]
    y_ticks = [214.58461, 188.34561, 162.10666, 135.88214, 109.64294, 83.40375]
    x_scale, x_zero = np.polyfit(np.arange(5) * 1000, x_ticks, 1)
    y_scale, y_zero = np.polyfit(np.arange(-2, 4), y_ticks, 1)
    bars = []
    for path in paths:
        x, top, right, bottom = path["rect"]
        color = path["color"]
        # The CO median model has a connected path. Observation bars are vertical single segments.
        if (color is not None and color[0] == 1 and 0.13 < color[1] < 0.14 and color[2] == 0
                and len(path["items"]) == 1 and x == right
                and x_ticks[0] < x < x_ticks[-1] and 140 < top < bottom <= y_ticks[0] + 1e-4):
            radius_pc = (x - x_zero) / x_scale
            source_radius_pc = round(radius_pc / 100) * 100
            if abs(source_radius_pc - radius_pc) > 0.03:
                raise ValueError("A selected CO bar does not lie on the published radial grid")
            clipped = abs(bottom - y_ticks[0]) < 1e-4
            bars.append({
                "radius_pc_at_3p9mpc": source_radius_pc,
                "radius_kpc_at_sparc_distance": source_radius_pc * distance_mpc / 3900,
                "lower_plotted_intensity_k_km_s": None if clipped else float(10**((bottom - y_zero) / y_scale)),
                "upper_plotted_intensity_k_km_s": float(10**((top - y_zero) / y_scale)),
                "lower_cap_clipped_at_plot_floor": clipped,
            })
    bars.sort(key=lambda bar: bar["radius_pc_at_3p9mpc"])
    if len(bars) != 19 or len({bar["radius_pc_at_3p9mpc"] for bar in bars}) != len(bars):
        raise ValueError("Did not recover all distinct CO observation bars")
    return bars


def ring_speed_squared(radius, ring_radius, mass):
    """Return R times the inward Newtonian acceleration outside a coplanar ring."""
    if ring_radius < 0 or not np.all(radius > ring_radius):
        raise ValueError("The ring must lie inside the sampled radii")
    parameter = 4 * ring_radius * radius / (radius + ring_radius)**2
    return G * mass / np.pi * (ellipk(parameter) / (radius + ring_radius) + ellipe(parameter) / (radius - ring_radius))


def evaluate(pdf):
    molecular = json.loads(MOLECULAR.read_text())
    halo = json.loads(HALO.read_text())
    distance = molecular["distance_mpc"]
    if distance != halo["distance_mpc"]:
        raise ValueError("Expected the same distance for CO and the compiled rotation comparison")
    bars = co_error_bars(pdf, distance)
    radius = np.asarray(halo["outer_force_radii_kpc"])
    mass = molecular["phangs_molecular_with_aperture_correction_msun"]
    # An illustrative support radius containing the plotted CO rings at the common distance.
    gas_radius = 3.5
    vmax2 = ring_speed_squared(radius, gas_radius, mass)
    nominal_cases = {}
    for name, cases in halo["nfw_plus_baryons"].items():
        nominal, = [case for case in cases if case["stellar_offset_dex"] == case["concentration_offset_dex"] == 0]
        speed = np.asarray(nominal["speed_km_s"])
        increase = np.sqrt(speed**2 + vmax2) - speed
        nominal_cases[name] = {
            "maximum_speed_increase_km_s": increase.tolist(),
            "maximum_additional_drop_km_s": float(increase[0]),
            "upper_bound_on_corrected_speed_drop_km_s": float(speed[0] - speed[-1] + increase[0]),
        }
    return {
        "inputs_sha256": {"lizee_arxiv_pdf": sha256(pdf), "molecular_mass": sha256(MOLECULAR), "halo": sha256(HALO)},
        "distance_mpc": distance,
        "lizee_fig_b16_co21_plotted_bars": bars,
        "conditional_newtonian_bound": {
            "assumed_max_cylindrical_gas_radius_kpc": gas_radius,
            "assumed_total_gas_mass_including_helium_msun": mass,
            "outer_radii_kpc": radius.tolist(),
            "maximum_newtonian_speed_squared_term_km2_s2": vmax2.tolist(),
            "fixed_nominal_nfw_plus_baryons": nominal_cases,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lizee_pdf", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = evaluate(args.lizee_pdf)
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
