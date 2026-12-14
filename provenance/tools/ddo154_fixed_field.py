#!/usr/bin/env python3
"""Render fixed-source cases and measure their compiled forces at observed radii."""

import argparse
from itertools import product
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
GRID_CAPACITY = {8: 3_200_000, 9: 25_600_000}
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


def source_for_box(root, box_kpc):
    metadata = root / "source_contract.json"
    source = json.loads(metadata.read_text())
    conversion = source["unit_length_cm"] / (box_kpc * KPC_CM)
    if np.isclose(conversion, 1, rtol=0, atol=2e-15):
        return source
    if source["gas_taper_end_code"] * conversion >= 0.5:
        raise ValueError("Resized box does not contain the baryonic disc")
    original = root / "original_box_source"
    original.mkdir()
    metadata.rename(original / metadata.name)
    # The length unit changes while the physical density unit stays fixed.
    # Both radius and surface density in the profile carry one inverse length.
    for name in ("star_profile_code.dat", "hi_profile_code.dat"):
        path = root / name
        path.rename(original / name)
        table = np.loadtxt(original / name, skiprows=1)
        with path.open("x") as handle:
            handle.write(f"{len(table)}\n")
            np.savetxt(handle, table * conversion, fmt="%.17e")
    source["unit_length_cm"] = box_kpc * KPC_CM
    source["surface_density_to_code_per_msun_pc2"] *= conversion
    for key in GEOMETRY:
        source[key] *= conversion
    metadata.write_text(json.dumps(source, indent=2, allow_nan=False) + "\n")
    return source


def render(root, template, external_fields=False, level=LEVEL, box_kpc=BOX_KPC):
    cases = gravity_cases(external_fields)
    if any((root / case).exists() for case in cases):
        raise FileExistsError("The DDO 154 run directory already contains rendered cases")
    source = source_for_box(root, box_kpc)
    text = Template(template.read_text())
    values = {
        "gravity_type": -5,
        "unit_length": source["unit_length_cm"],
        "unit_density": source["unit_density_g_cm3"],
        "unit_time": UNITS_TIME_S,
        "level": level,
        "ngridtot": GRID_CAPACITY[level],
        "profiles": ",".join(format(source[key], ".17e") for key in GEOMETRY),
    }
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


def disc_plane_force_components(force, radius_kpc, source, *, nphi=64):
    cells = force.shape[1]
    extent = radius_kpc * KPC_CM / source["unit_length_cm"]
    if np.any(extent <= 0) or np.any(extent + 1 / cells >= 0.5):
        raise ValueError("Observation radii leave the sampled domain")
    angle = 2 * np.pi * np.arange(nphi) / nphi
    x, y = np.cos(angle), np.sin(angle)
    origin = (cells - 1) / 2
    xi = origin + cells * extent[:, None] * x
    yi = origin + cells * extent[:, None] * y
    zi = np.full_like(xi, origin)
    gx = map_coordinates(force[0], [xi, yi, zi], order=1)
    gy = map_coordinates(force[1], [xi, yi, zi], order=1)
    return -(gx * x + gy * y), -gx * y + gy * x


def disc_force_measures(force, radius_kpc, source):
    inward, tangential = disc_plane_force_components(force, radius_kpc, source)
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


def geometry_sensitivity(root, catalogue, labels, radii, observed, disc_force):
    catalogue_rows = [line.split() for line in catalogue.read_text().splitlines()
                      if line.split()[:1] == ["DDO154"]]
    if len(catalogue_rows) != 1:
        raise ValueError("Expected one DDO 154 SPARC catalogue record")
    record = catalogue_rows[0]
    distance, distance_error = map(float, record[2:4])
    sparc_i, sparc_i_error = map(float, record[5:7])
    source = json.loads((root / "source_contract.json").read_text())
    if distance != source["distance_mpc"] or not 0 < distance_error < distance:
        raise ValueError("SPARC geometry disagrees with the reference source distance")

    # Iorio et al. Table 2 gives a common inclination of 67.9 +/- 1.1 deg.
    iorio = root / "ddo154_onlinetab.txt"
    inclinations = re.findall(r"(?m)^# Mean Inclination: ([0-9.]+) degree$", iorio.read_text())
    if inclinations != ["67.9"]:
        raise ValueError("The DDO 154 Iorio inclination differs from the published input")
    iorio_mask = np.asarray(labels) == "Iorio2017"
    rotation_sq = observed**2
    if np.any(iorio_mask):
        # Match the radius cut in analyze() while preserving measured Vc rounding.
        _, _, iorio_radius, _, _ = iorio_profile(iorio)
        rotation_sq[iorio_mask] = np.loadtxt(iorio, usecols=2)[iorio_radius >= 1]**2
    inclination = np.where(iorio_mask, 67.9, sparc_i)
    inclination_error = np.where(iorio_mask, 1.1, sparc_i_error)
    if not np.all((inclination_error > 0) & (inclination - inclination_error > 0)
                  & (inclination + inclination_error < 90)):
        raise ValueError("Invalid DDO 154 inclination bounds")

    speed_key = "radial_force_equivalent_speed_km_s"
    isolated = disc_force["qumond"][speed_key]
    rows = []
    for distance_offset, inclination_offset in product((-1, 0, 1), repeat=2):
        d = distance + distance_offset * distance_error
        ratio = d / distance
        trial_i = inclination + inclination_offset * inclination_error
        sin_ratio = np.sin(np.deg2rad(inclination)) / np.sin(np.deg2rad(trial_i))
        # Keep the Iorio pressure term fixed. For SPARC the whole tabulated
        # velocity is treated as the rotation term in this projection test.
        target_speed = np.sqrt(observed**2 + (sin_ratio**2 - 1) * rotation_sq)
        for model, forces in disc_force.items():
            speed = forces[speed_key] * np.sqrt(ratio)
            for j, label in enumerate(labels):
                rows.append({
                    "model": model, "observation": label, "reference_radius_kpc": radii[j],
                    "distance_offset_in_catalogue_errors": distance_offset,
                    "inclination_offset_in_reported_errors": inclination_offset,
                    "distance_mpc": d, "inclination_deg": trial_i[j], "radius_kpc": radii[j] * ratio,
                    "adjusted_observed_speed_km_s": target_speed[j],
                    "radial_force_equivalent_speed_km_s": speed[j],
                    "model_minus_observed_speed_km_s": speed[j] - target_speed[j],
                    "model_minus_isolated_qumond_speed_km_s": speed[j] - isolated[j] * np.sqrt(ratio),
                    "log10_gobs_change_dex": 2 * np.log10(target_speed[j] / observed[j]) - np.log10(ratio),
                })
    write_csv(root / "geometry_sensitivity.csv", rows)
    return {
        "rows": len(rows), "distance_mpc_and_error": [distance, distance_error],
        "inclination_deg_and_error": {"SPARC": [sparc_i, sparc_i_error], "Iorio2017": [67.9, 1.1]},
        "distance": "Angular homology of all lengths including heights and box, fixed surface densities and external acceleration.",
        "inclination": "Kinematic projection only, fixed mass geometry and Iorio asymmetric-drift term.",
        "scope": "Common changes across all rings, reported separately by tracer and paired radius convention.",
    }


def analyze(root, angular_radii=None, external_fields=False, catalogue=None, level=LEVEL, box_kpc=BOX_KPC):
    source = json.loads((root / "source_contract.json").read_text())
    cells = 2**level
    if not np.isclose(source["unit_length_cm"], box_kpc * KPC_CM, rtol=2e-15, atol=0):
        raise ValueError("The source does not use the requested physical box size")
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
    density = density_reference(root, source, cells)
    a0_code = A0_CGS * UNITS_TIME_S**2 / source["unit_length_cm"]
    reference = discrete_reference(density, 1 / cells, a0_code)

    disc_force = {}
    cases = {}
    for model, vector in gravity_cases(external_fields).items():
        if model in MODELS:
            ref = reference[MODELS.index(model)]
        else:
            external_code = np.asarray(vector) * (UNITS_TIME_S**2 / source["unit_length_cm"])
            _, ref = discrete_reference(density, 1 / cells, a0_code, external_code)
        output = root / model / "output_00001"
        check_units(output, source)
        force, positions, box, mesh = read_uniform_snapshot(output / "data_00001.h5")
        del positions
        if box != 1 or mesh != cells:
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
                item["cells"] != cells**3 or item["updated_cells"] != cells**3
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
        "box_kpc": box_kpc,
        "mesh": cells,
        "dx_kpc": box_kpc / cells,
        "baryon_source": {
            "stellar_mass_to_light": source["stellar_mass_to_light"],
            "stellar_mass_msun": source["stellar_mass_msun"],
            "gas_mass_msun_including_helium": source["gas_mass_msun_including_helium"],
            "gas_exp_scaleheight_kpc": source["gas_exp_scaleheight_code"] * box_kpc,
        },
        "gravity_diagnostics": cases,
        "qumond_source_calls": cases["qumond"]["source_calls"],
        "rotation_rows": len(rows),
    }
    if catalogue is not None:
        report["geometry_sensitivity"] = geometry_sensitivity(root, catalogue, labels, radii, observed, disc_force)
    (root / "analysis.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--render", type=Path, metavar="TEMPLATE")
    parser.add_argument("--angular-radii", type=Path, help="Carignan & Beaulieu Table 6")
    parser.add_argument("--catalogue", type=Path, help="SPARC catalogue for the distance and inclination sensitivity")
    parser.add_argument("--external-fields", action="store_true", help="test both DDO 154 environment magnitudes and directions")
    parser.add_argument("--level", type=int, choices=GRID_CAPACITY, default=LEVEL)
    parser.add_argument("--box-kpc", type=float, choices=(32., BOX_KPC), default=BOX_KPC)
    options = parser.parse_args()
    if options.render:
        render(options.root, options.render, options.external_fields, options.level, options.box_kpc)
    else:
        analyze(options.root, options.angular_radii, options.external_fields, options.catalogue,
                options.level, options.box_kpc)
