#!/usr/bin/env python3
"""Render fixed-source cases and measure their compiled forces at observed radii."""

import argparse
import json
from pathlib import Path
import re
from string import Template

import numpy as np
from scipy.ndimage import map_coordinates

from analyze_qumond_spherical_reference import A0_CGS, UNITS_TIME_S, discrete_reference, read_uniform_snapshot
from analyze_qumond_source_diagnostic import parse_log
from ddo154_hi_force import iorio_profile, observations, original_angular_radii, write_csv
from ddo154_prepare_fixed_source import BOX_KPC, PC_CM


LEVEL = 8
MESH = 2**LEVEL
KPC_CM = 1e3 * PC_CM
MODELS = ("newtonian", "qumond")
# Chae et al. (2021) Table 3, DDO 154 log10(g_N,ext/a0) medians.
ENVIRONMENT_LOG10 = {"no_clustering": -3.052, "max_clustering": -2.166}
GEOMETRY = (
    "star_exp_scaleheight_code", "gas_exp_scaleheight_code",
    "gas_taper_start_code", "gas_taper_end_code",
)


def gravity_cases(external_fields):
    cases = dict.fromkeys(MODELS, (0.0, 0.0, 0.0))
    if external_fields:
        for scenario, log_e in ENVIRONMENT_LOG10.items():
            g_cgs = A0_CGS * 10**log_e
            cases[f"qumond_{scenario}_in_plane"] = (g_cgs, 0.0, 0.0)
            cases[f"qumond_{scenario}_normal"] = (0.0, 0.0, g_cgs)
    return cases


def render(root, template, external_fields=False):
    source = json.loads((root / "source_contract.json").read_text())
    text = Template(template.read_text())
    values = {
        "unit_length": source["unit_length_cm"],
        "unit_density": source["unit_density_g_cm3"],
        "unit_time": UNITS_TIME_S,
        "profiles": ",".join(format(source[key], ".17e") for key in GEOMETRY),
    }
    cases = gravity_cases(external_fields)
    for model, vector in cases.items():
        case = root / model
        case.mkdir()
        effective = case / "effective.nml"
        field = ",".join(f"{component:.17e}" if component else "0.0" for component in vector)
        flag = ".false." if model == "newtonian" else ".true."
        effective.write_text(text.substitute(mond=flag, external_field=field, **values))
        (case / "effective_namelist_path.txt").write_text(str(effective.resolve()) + "\n")
    (root / "cases.txt").write_text("\n".join(cases) + "\n")


def density_reference(root, source, cells):
    step = 1 / cells
    x = (np.arange(cells) + 0.5) * step - 0.5
    r = np.hypot(x[:, None], x[None, :])
    z = np.abs(x)
    stars, gas = (np.loadtxt(root / name, skiprows=1)
                  for name in ("star_profile_code.dat", "hi_profile_code.dat"))
    star_sigma = np.interp(r, *stars.T, right=0.0)
    gas_sigma = np.interp(r, *gas.T)
    taper_start, taper_end = (source[key] for key in GEOMETRY[2:])
    gas_sigma *= np.clip((taper_end - r) / (taper_end - taper_start), 0, 1)

    def vertical(height):
        return np.exp(-(z - step / 2) / height) * (-np.expm1(-step / height)) / (2 * step)

    stellar = star_sigma[:, :, None] * vertical(source[GEOMETRY[0]])
    atomic = gas_sigma[:, :, None] * vertical(source[GEOMETRY[1]])
    return stellar + atomic


def check_units(output, source):
    text = (output / "info_00001.txt").read_text()
    for key, expected in (("unit_l", source["unit_length_cm"]),
                          ("unit_d", source["unit_density_g_cm3"]), ("unit_t", UNITS_TIME_S)):
        matches = re.findall(rf"(?m)^\s*{key}\s*=\s*([^\s]+)", text)
        if len(matches) != 1 or not np.isclose(float(matches[0].replace("D", "E")), expected, rtol=1e-12, atol=0):
            raise ValueError(f"Snapshot has wrong {key} in {output}")


def disc_force_measures(force, radius_kpc, source):
    cells = force.shape[1]
    extent = radius_kpc * KPC_CM / source["unit_length_cm"]
    if np.any(extent <= 0) or np.any(extent + 1 / cells >= 0.5):
        raise ValueError("Observation radii leave the sampled domain")
    angle = 2 * np.pi * np.arange(64) / 64
    x, y = np.cos(angle), np.sin(angle)
    origin = (cells - 1) / 2
    xi = origin + cells * extent[:, None] * x
    yi = origin + cells * extent[:, None] * y
    zi = np.full_like(xi, origin)
    gx = map_coordinates(force[0], [xi, yi, zi], order=1)
    gy = map_coordinates(force[1], [xi, yi, zi], order=1)
    inward = -(gx * x + gy * y)
    tangential = -gx * y + gy * x
    radial_median = np.median(inward, axis=1)
    accel_cgs = radial_median * source["unit_length_cm"] / UNITS_TIME_S**2
    if np.any(accel_cgs <= 0) or not np.isfinite(accel_cgs).all():
        raise ValueError("Circular speed is undefined where the median force does not point inward")
    return {
        "radial_force_equivalent_speed_km_s": np.sqrt(accel_cgs * radius_kpc * KPC_CM) / 1e5,
        "tangential_rms_over_radial_median": np.sqrt(np.mean(tangential**2, axis=1)) / radial_median,
        "radial_rms_about_median_over_radial_median": (
            np.sqrt(np.mean((inward - radial_median[:, None])**2, axis=1)) / radial_median
        ),
    }


def analyze(root, angular_radii=None, external_fields=False):
    source = json.loads((root / "source_contract.json").read_text())
    sparc_r, _, sparc_v, sparc_e = observations(root / "MassModels_Lelli2016c.mrt")
    _, _, iorio_r, iorio_v, iorio_e = iorio_profile(root / "ddo154_onlinetab.txt")
    use_iorio = iorio_r >= 1
    labels = ["SPARC"] * sparc_r.size + ["Iorio2017"] * int(np.count_nonzero(use_iorio))
    radii = np.r_[sparc_r, iorio_r[use_iorio]]
    observed = np.r_[sparc_v, iorio_v[use_iorio]]
    errors = np.r_[sparc_e, iorio_e[use_iorio]]
    if angular_radii:
        labels += ["Carignan_Beaulieu_1989_paired_SPARC"] * sparc_r.size
        radii = np.r_[radii, original_angular_radii(angular_radii, sparc_v, sparc_e)]
        observed = np.r_[observed, sparc_v]
        errors = np.r_[errors, sparc_e]
    density = density_reference(root, source, MESH)
    a0_code = A0_CGS * UNITS_TIME_S**2 / source["unit_length_cm"]
    reference = discrete_reference(density, 1 / MESH, a0_code)

    disc_force = {}
    cases = {}
    for model, vector in gravity_cases(external_fields).items():
        if model in MODELS:
            ref = reference[MODELS.index(model)]
        else:
            external_code = np.asarray(vector) * (UNITS_TIME_S**2 / source["unit_length_cm"])
            _, ref = discrete_reference(density, 1 / MESH, a0_code, external_code)
        output = root / model / "output_00001"
        check_units(output, source)
        force, positions, box, mesh = read_uniform_snapshot(output / "data_00001.h5")
        del positions
        if box != 1 or mesh != MESH:
            raise ValueError(f"Unexpected grid in {model}")
        normalized_error = float(np.linalg.norm(force - ref) / np.linalg.norm(ref))
        if not np.isfinite(normalized_error) or normalized_error > 1e-6:
            raise ValueError(f"{model} discrete force agreement failed: {normalized_error}")
        cases[model] = {"force_relative_l2_vs_discrete_reference": normalized_error,
                        "external_newtonian_acceleration_cgs": vector}
        disc_force[model] = disc_force_measures(force, radii, source)
        del force
        if model.startswith("qumond"):
            diagnostics, _, _ = parse_log((root / model / "run.log").read_text(), allow_source_only=True)
            if not diagnostics or any(
                item["cells"] != MESH**3 or item["updated_cells"] != MESH**3
                or item["skipped_cells"] != 0 or item["missing_face_links"] != 0
                or not item["fields"]["phantom_source"]["rms"] > 0
                for item in diagnostics
            ):
                raise ValueError(f"Incomplete periodic QUMOND source diagnostics for {model}")
            cases[model]["source_calls"] = len(diagnostics)
    speed_key = "radial_force_equivalent_speed_km_s"
    isolated_speed = disc_force["qumond"][speed_key]
    rows = [
        {"observation": label, "radius_kpc": radius, "vobs_km_s": v_obs, "vobs_error_km_s": error,
         "v_baryon_newton_km_s": vb, "v_qumond_km_s": vq, "qumond_minus_observed_km_s": vq - v_obs,
         "gbar_m_s2": vb**2 * 1e8 / (100 * radius * KPC_CM),
         "gobs_m_s2": v_obs**2 * 1e8 / (100 * radius * KPC_CM)}
        for label, radius, v_obs, error, vb, vq in zip(
            labels, radii, observed, errors, disc_force["newtonian"][speed_key], isolated_speed
        )
    ]
    write_csv(root / "rotation_curves.csv", rows)
    if external_fields:
        external_rows = []
        for model, forces in disc_force.items():
            if model in MODELS:
                continue
            for index, radius in enumerate(radii):
                speed = forces[speed_key][index]
                external_rows.append({
                    "model": model, "observation": labels[index], "radius_kpc": radius,
                    "vobs_km_s": observed[index], "vobs_error_km_s": errors[index],
                    "difference_from_isolated_equivalent_speed_km_s": speed - isolated_speed[index],
                    "equivalent_speed_minus_observed_km_s": speed - observed[index],
                    **{name: values[index] for name, values in forces.items()},
                })
        write_csv(root / "external_force_response.csv", external_rows)
    report = {
        "scope": "native periodic uniform fixed-source forces and observational residuals",
        "box_kpc": BOX_KPC,
        "mesh": MESH,
        "dx_kpc": BOX_KPC / MESH,
        "gravity_diagnostics": cases,
        "qumond_source_calls": cases["qumond"]["source_calls"],
        "rotation_rows": len(rows),
    }
    (root / "analysis.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--render", type=Path, metavar="TEMPLATE")
    parser.add_argument("--angular-radii", type=Path, help="Carignan & Beaulieu Table 6")
    parser.add_argument("--external-fields", action="store_true", help="test both DDO 154 environment magnitudes and directions")
    options = parser.parse_args()
    if options.render:
        render(options.root, options.render, options.external_fields)
    else:
        analyze(options.root, options.angular_radii, options.external_fields)
