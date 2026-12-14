"""Measure mesh sensitivity of the frozen-radius DDO 52 force predictions."""

import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ddo52_fixed_field import (
    A0_CGS, LIGHT, MAPS, MODELS, PRIMARY, REDUCTIONS, UNITS_TIME_S,
    AZIMUTH_SELECTIONS, contrast, density_reference, discrete_phantom_density, discrete_reference,
    halo_predictions, ring_accelerations, setup,
)
from analyze_qumond_spherical_reference import fourth_order_force, periodic_poisson
from ddo52_prepare_disc_map import OH2015_CENTER, OH2015_INC, OH2015_PA, prepare
from ddo154_compare_baryon_sources import verify_product
from ddo154_hi_force import write_csv
from ngc2403_cpu512_radial_holdout import sha256


MESHES = (128, 256, 512)
HALO_COLUMNS = {"nfw": "primary_contrast_dex", "dc14": "dc14_primary_contrast_dex"}


def matched_gaps(by_case):
    for halo_key, column in HALO_COLUMNS.items():
        scenarios = [case["halos"] for case in by_case.values()]
        for matched in zip(*scenarios, strict=True):
            scenario = matched[0]
            identity = (scenario["stellar_offset_dex"], scenario["concentration_offset_dex"])
            for other in matched[1:]:
                if identity != (other["stellar_offset_dex"], other["concentration_offset_dex"]):
                    raise ValueError("Halo scenarios are not paired across meshes")
            halo_contrasts = [row[column] for row in matched]
            if any(value is None for value in halo_contrasts):
                if not all(value is None for value in halo_contrasts):
                    raise ValueError("Halo calibration radius changed across meshes")
                continue
            gap = [case["qumond"] - value for case, value in zip(by_case.values(), halo_contrasts)]
            yield halo_key, identity, gap


def gap_rows(weighting, by_mesh):
    for halo, identity, gap in matched_gaps(by_mesh):
        yield dict(
            weighting=weighting, halo=halo,
            stellar_offset_dex=identity[0], concentration_offset_dex=identity[1],
            gap_128_dex=gap[0], gap_256_dex=gap[1], gap_512_dex=gap[2],
            coarse_difference_dex=gap[1] - gap[0], fine_difference_dex=gap[2] - gap[1],
            three_grid_span_dex=max(gap) - min(gap),
            same_sign=bool(min(gap) > 0 or max(gap) < 0),
        )


def model_ranges(cases):
    qumond = [case["qumond"] for case in cases]
    qumond_min, qumond_max = min(qumond), max(qumond)
    ranges = {"qumond": [qumond_min, qumond_max]}
    for halo_key, column in HALO_COLUMNS.items():
        values = [scenario[column] for case in cases for scenario in case["halos"]
                  if scenario[column] is not None]
        if values:
            halo_min, halo_max = min(values), max(values)
            ranges[halo_key] = {
                "contrast_range_dex": [halo_min, halo_max],
                "halo_min_minus_qumond_max_dex": halo_min - qumond_max,
                "qumond_min_minus_halo_max_dex": qumond_min - halo_max,
            }
    return ranges


def source_inputs():
    metadata = json.loads((MAPS / "sources.json").read_text())
    source = metadata["source"]
    light = json.loads(LIGHT.read_text())
    if sha256(LIGHT) != metadata["stars"]["input_sha256"]["summary.json"]:
        raise ValueError("Stellar photometry differs from the source map provenance")
    angles = np.asarray(light["ring_centers_arcsec"])
    np.testing.assert_array_equal(angles, np.arange(9, 109, 9))
    radii = angles * light["kpc_per_arcsec"]
    primary = np.flatnonzero(np.isin(angles, PRIMARY))
    return metadata, source, light, angles, radii, primary


def mass_map(metadata, weighting, directory=MAPS):
    gas = metadata["gas"][weighting]
    path = directory / f"{weighting}_disc_map_code.dat.gz"
    if sha256(path) != gas["packed_map_sha256"]:
        raise ValueError(f"Unexpected prepared mass map {path}")
    return path, metadata["stars"]["mass_msun"], gas["gas_mass_with_helium_msun"]


def radial_fields(path, source, mesh, radii, stellar_mass, gas_mass, *, stellar_scale=1., box_scale=1.):
    masses = [stellar_mass * stellar_scale, gas_mass]
    density = density_reference(path, source, mesh, masses, stellar_scale=stellar_scale, box_scale=box_scale)
    geometry = {**source, "unit_length_cm": source["unit_length_cm"] * box_scale}
    a0_code = A0_CGS * UNITS_TIME_S**2 / geometry["unit_length_cm"]
    forces = discrete_reference(density, 1 / mesh, a0_code)
    return {model: ring_accelerations(force, radii, geometry)[0][0]
            for model, force in zip(MODELS, forces, strict=True)}


def profiles(output, *, baseline_only=False):
    metadata, source, light, angles, radii, primary = source_inputs()
    stellar_mass = light["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
    meshes = (256,) if baseline_only else MESHES
    rings, gaps, baseline = [], [], []
    cases_by_mesh = {mesh: [] for mesh in meshes}
    for weighting in REDUCTIONS:
        path, map_stars, gas_mass = mass_map(metadata, weighting)
        by_mesh = {}
        for mesh in meshes:
            radial = radial_fields(path, source, mesh, radii, map_stars, gas_mass)
            nominal, scenarios, _ = halo_predictions(radii, primary, stellar_mass, radial["newtonian"], weighting)
            q = contrast(radii[primary], radial["qumond"][primary])
            if q is None:
                raise ValueError("Expected positive radial QUMOND acceleration on the primary triplet")
            by_mesh[mesh] = dict(qumond=q, halos=scenarios)
            cases_by_mesh[mesh].append(by_mesh[mesh])
            if baseline_only:
                for halo, identity, (gap,) in matched_gaps(by_mesh):
                    baseline.append(dict(weighting=weighting, halo=halo,
                        stellar_offset_dex=identity[0], concentration_offset_dex=identity[1],
                        qumond_contrast_dex=q, halo_contrast_dex=q-gap, qumond_minus_halo_dex=gap))
            for model, acceleration in (radial | nominal).items():
                for angle, radius, value in zip(angles, radii, acceleration, strict=True):
                    rings.append(dict(weighting=weighting, mesh=mesh, angle_arcsec=angle,
                                      radius_kpc=radius, model=model, g_m_s2=value))
            print(f"{weighting} {mesh} QUMOND contrast {q:.10g} dex", flush=True)
        if not baseline_only:
            gaps.extend(gap_rows(weighting, by_mesh))

    if baseline_only:
        write_csv(output / "baseline_rings.csv", rings)
        write_csv(output / "baseline_gaps.csv", baseline)
        return

    write_csv(output / "resolution_rings.csv", rings)
    write_csv(output / "resolution_gaps.csv", gaps)
    (output / "resolution_summary.json").write_text(json.dumps({
        "box_kpc": source["box_kpc"],
        "meshes": list(MESHES),
        "primary_arcsec": list(PRIMARY),
        "signed_gap": "QUMOND minus halo contrast in log10 inward acceleration",
        "n_scenarios": len(gaps),
        "n_with_same_sign_at_all_meshes": sum(row["same_sign"] for row in gaps),
        "largest_fine_change_dex": max(abs(row["fine_difference_dex"]) for row in gaps),
        "smallest_fine_gap_dex": min(abs(row["gap_512_dex"]) for row in gaps),
        "independent_model_ranges_dex": {
            "by_mesh": {mesh: model_ranges(cases) for mesh, cases in cases_by_mesh.items()},
            "all_meshes": model_ranges([case for cases in cases_by_mesh.values() for case in cases]),
        },
        "scope": "periodic reference, fixed source and halo family, no observed velocities",
    }, indent=2, allow_nan=False) + "\n")


def box_profiles(output):
    metadata, source, light, angles, radii, primary = source_inputs()
    if source["box_kpc"] != 64:
        raise ValueError("The DDO 52 box comparison requires the archived 64 kpc source")
    stellar_mass = light["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
    rings, gaps = [], []
    for weighting in REDUCTIONS:
        path, map_stars, gas_mass = mass_map(metadata, weighting)
        by_box = {}
        for scale in (1, 2):
            mesh, box = 256 * scale, 64 * scale
            radial = radial_fields(path, source, mesh, radii, map_stars, gas_mass, box_scale=scale)
            nominal, scenarios, _ = halo_predictions(radii, primary, stellar_mass, radial["newtonian"], weighting)
            q = contrast(radii[primary], radial["qumond"][primary])
            if q is None:
                raise ValueError("Expected positive QUMOND acceleration on the primary triplet")
            by_box[box] = dict(qumond=q, halos=scenarios)
            for model, force in (radial | nominal).items():
                for angle, radius, value in zip(angles, radii, force, strict=True):
                    rings.append(dict(weighting=weighting, box_kpc=box, cell_width_kpc=box / mesh,
                                      model=model, angle_arcsec=angle, radius_kpc=radius, g_m_s2=value))
            print(f"{weighting} {box} kpc QUMOND contrast {q:.10g} dex", flush=True)
        for halo, identity, (small, large) in matched_gaps(by_box):
            gaps.append(dict(
                weighting=weighting, halo=halo, stellar_offset_dex=identity[0],
                concentration_offset_dex=identity[1], gap_64_kpc_dex=small, gap_128_kpc_dex=large,
                signed_change_dex=large-small, same_sign=bool(small * large > 0),
            ))
    write_csv(output / "box_rings.csv", rings)
    write_csv(output / "box_gaps.csv", gaps)


def external_field_profiles(output):
    metadata, source, light, angles, radii, primary = source_inputs()
    stellar_mass = light["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
    fields = (
        ("isolated", (0., 0., 0.)),
        ("axis_0p001", (0., 0., .001)), ("major_0p001", (.001, 0., 0.)),
        ("axis_0p01", (0., 0., .01)), ("major_0p01", (.01, 0., 0.)),
    )
    mesh = 256
    dx = 1 / mesh
    a0_code = A0_CGS * UNITS_TIME_S**2 / source["unit_length_cm"]
    profiles, comparisons = [], []
    for weighting in REDUCTIONS:
        path, map_stars, gas_mass = mass_map(metadata, weighting)
        density = density_reference(path, source, mesh, [map_stars, gas_mass])
        newtonian = fourth_order_force(periodic_poisson(density, dx), dx)
        radial_n = ring_accelerations(newtonian, radii, source)[0]
        normalizations, _, _ = halo_predictions(radii, primary, stellar_mass, radial_n[0], weighting)
        nfw_force = normalizations["nfw_plus_baryons"] - radial_n[0]
        nfw_contrasts = [contrast(radii[primary], a[primary]) for a in radial_n + nfw_force]
        for name, vector in fields:
            external = a0_code * np.asarray(vector)
            phantom = discrete_phantom_density(newtonian, dx, a0_code, external)
            qumond = fourth_order_force(periodic_poisson(density + phantom, dx), dx)
            radial, _, tangential = ring_accelerations(qumond, radii, source)
            del phantom, qumond
            for selection, acceleration, nfw in zip(AZIMUTH_SELECTIONS, radial, nfw_contrasts, strict=True):
                q = contrast(radii[primary], acceleration[primary])
                comparisons.append(dict(
                    weighting=weighting, field_case=name, g_next_over_a0=float(np.linalg.norm(vector)),
                    selection=selection, qumond_contrast_dex=q,
                    nfw_contrast_dex=nfw, qumond_minus_nfw_dex=q - nfw if q is not None and nfw is not None else None,
                ))
                for angle, value, transverse in zip(angles, acceleration, tangential, strict=True):
                    profiles.append(dict(
                        weighting=weighting, field_case=name, selection=selection, angle_arcsec=angle,
                        g_radial_m_s2=value, full_ring_g_tangential_rms_m_s2=transverse,
                    ))
    write_csv(output / "external_field_rings.csv", profiles)
    write_csv(output / "external_field_gaps.csv", comparisons)


def photometry_profiles(output):
    metadata, source, light, angles, radii, primary = source_inputs()
    stellar_masses = light["mass_Msun_ML05"]
    baseline = "measured_inner_plus_outer_exponential"
    photometries = (baseline, "S4G_asymptotic", "Dale_aperture")
    mesh = 256
    profiles = []
    comparisons = []
    for weighting in REDUCTIONS:
        path, map_stars, gas_mass = mass_map(metadata, weighting)
        for method in photometries:
            stellar_mass = stellar_masses[method]
            stellar_scale = stellar_mass / stellar_masses[baseline]
            radial = radial_fields(path, source, mesh, radii, map_stars, gas_mass, stellar_scale=stellar_scale)
            adjusted_halo, scenarios, rvir = halo_predictions(
                radii, primary, stellar_mass, radial["newtonian"], weighting
            )
            if method == baseline:
                baseline_halo_force = {
                    model: force - radial["newtonian"] for model, force in adjusted_halo.items()
                }
                baseline_is_calibrated = bool(np.all(radii[primary] > .01 * rvir)
                                              and np.all(radii[primary] < rvir))
            fixed_halo = {model: radial["newtonian"] + force for model, force in baseline_halo_force.items()}
            q = contrast(radii[primary], radial["qumond"][primary])
            if q is None:
                raise ValueError("Expected positive QUMOND acceleration on the primary triplet")
            for row in scenarios:
                for halo, column in HALO_COLUMNS.items():
                    h = row[column]
                    comparisons.append(dict(
                        weighting=weighting, photometry=method, stellar_scale=stellar_scale,
                        stellar_mass_msun=stellar_mass, halo=halo, halo_assignment="from_rescaled_light",
                        stellar_offset_dex=row["stellar_offset_dex"],
                        concentration_offset_dex=row["concentration_offset_dex"],
                        qumond_contrast_dex=q, halo_contrast_dex=h,
                        qumond_minus_halo_dex=q - h if h is not None else None,
                    ))
            for model, force in fixed_halo.items():
                h = (contrast(radii[primary], force[primary])
                     if model != "dc14_plus_baryons" or baseline_is_calibrated else None)
                comparisons.append(dict(
                    weighting=weighting, photometry=method, stellar_scale=stellar_scale,
                    stellar_mass_msun=stellar_mass, halo=model.removesuffix("_plus_baryons"),
                    halo_assignment="fixed_baseline_nominal", stellar_offset_dex=0., concentration_offset_dex=0.,
                    qumond_contrast_dex=q, halo_contrast_dex=h,
                    qumond_minus_halo_dex=q - h if h is not None else None,
                ))
            for model, force in (radial | adjusted_halo).items():
                for angle, radius, value in zip(angles, radii, force, strict=True):
                    profiles.append(dict(weighting=weighting, photometry=method, stellar_scale=stellar_scale,
                                         model=model, angle_arcsec=angle, radius_kpc=radius, g_m_s2=value))
            print(f"{weighting} {method} {stellar_scale:.6g} QUMOND contrast {q:.10g} dex", flush=True)

    write_csv(output / "photometry_rings.csv", profiles)
    write_csv(output / "photometry_gaps.csv", comparisons)


def geometry_profiles(output, radio_directory):
    metadata, source, light, angles, radii, primary = source_inputs()
    alternate = output / "oh2015"
    alternate.mkdir()
    prepare(radio_directory, alternate, center=OH2015_CENTER, inclination=OH2015_INC, position_angle=OH2015_PA)
    other = json.loads((alternate / "sources.json").read_text())
    if other["source"] != source or other["stars"] != metadata["stars"]:
        raise ValueError("Only the H I geometry should change in the DDO 52 geometry comparison")
    stellar_mass = light["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
    rings, gaps = [], []
    for weighting in REDUCTIONS:
        reference_map, _, _ = mass_map(metadata, weighting)
        alternate_map, _, _ = mass_map(other, weighting, alternate)
        np.testing.assert_array_equal(
            np.loadtxt(reference_map, skiprows=2, usecols=(0,)),
            np.loadtxt(alternate_map, skiprows=2, usecols=(0,)),
        )
        by_geometry = {}
        for label, case, directory in (("iorio2017", metadata, MAPS), ("oh2015", other, alternate)):
            path, stars, gas = mass_map(case, weighting, directory)
            radial = radial_fields(path, source, 256, radii, stars, gas)
            nominal, halos, _ = halo_predictions(radii, primary, stellar_mass, radial["newtonian"], weighting)
            q = contrast(radii[primary], radial["qumond"][primary])
            if q is None:
                raise ValueError("Expected positive QUMOND acceleration on the primary triplet")
            by_geometry[label] = dict(qumond=q, halos=halos)
            for model, acceleration in (radial | nominal).items():
                for angle, radius, value in zip(angles, radii, acceleration, strict=True):
                    rings.append(dict(weighting=weighting, geometry=label, model=model, angle_arcsec=angle,
                                      radius_kpc=radius, g_m_s2=value))
        for halo, identity, (reference, changed) in matched_gaps(by_geometry):
            gaps.append(dict(
                weighting=weighting, halo=halo, stellar_offset_dex=identity[0],
                concentration_offset_dex=identity[1], gap_iorio2017_dex=reference, gap_oh2015_dex=changed,
                signed_change_dex=changed-reference, same_sign=bool(changed * reference > 0),
            ))
    write_csv(output / "geometry_rings.csv", rings)
    write_csv(output / "geometry_gaps.csv", gaps)


def checked_products(run, marker, products):
    if (run / "COMPLETE").read_text().strip() != marker:
        raise ValueError(f"Incomplete DDO 52 run at {run}")
    manifest = {}
    for line in (run / "results.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        if name in manifest:
            raise ValueError(f"Duplicate manifest entry at {run / name}")
        manifest[name] = digest
    for name in products:
        verify_product(run, name, manifest)
    return manifest


def read_profiles(path, *, reference):
    models = (*MODELS, "nfw_plus_baryons", "dc14_plus_baryons")
    angles = tuple(range(9, 109, 9))
    rows = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if reference and int(row["mesh"]) != 256:
                continue
            key = row["weighting"], row["model"], float(row["angle_arcsec"])
            if key in rows:
                raise ValueError(f"Duplicate ring in {path}: {key}")
            column = "g_m_s2" if reference else "g_radial_m_s2"
            values = float(row["radius_kpc"]), float(row[column])
            if not np.isfinite(values).all():
                raise ValueError(f"Nonfinite ring in {path}: {key}")
            rows[key] = values
    expected = {(weighting, model, angle) for weighting in REDUCTIONS for model in models for angle in angles}
    if rows.keys() != expected:
        raise ValueError(f"Incomplete or unexpected ring set at {path}")
    return {
        (weighting, model): np.asarray([rows[weighting, model, angle] for angle in angles])
        for weighting in REDUCTIONS for model in models
    }


def compare_profiles(compiled, reference):
    records = []
    primary = np.flatnonzero(np.isin(np.arange(9, 109, 9), PRIMARY))
    for (weighting, model), native in compiled.items():
        expected = reference[weighting, model]
        np.testing.assert_array_equal(native[:, 0], expected[:, 0])
        accelerations = expected[:, 1]
        diff = native[:, 1] - accelerations
        scale = np.linalg.norm(accelerations)
        if not np.isfinite(scale) or scale <= 0 or np.any(accelerations[primary] <= 0):
            raise ValueError(f"Invalid reference accelerations for {weighting}/{model}")
        relative_l2 = np.linalg.norm(diff) / scale
        primary_max = np.max(np.abs(diff[primary]) / accelerations[primary])
        if max(relative_l2, primary_max) > 1e-6:
            raise ValueError(
                f"LagRamses/reference disagreement for {weighting}/{model}: "
                f"L2={relative_l2:.3g}, primary max={primary_max:.3g}"
            )
        r = native[primary, 0]
        records.append(dict(weighting=weighting, model=model, relative_l2=relative_l2,
                            primary_max_relative=primary_max,
                            contrast_difference_dex=contrast(r, native[primary, 1])
                            - contrast(r, accelerations[primary])))
    return records


def bridge(native_run, reference_run, output):
    native_manifest = checked_products(native_run, "FIELD_PREDICTIONS_COMPLETE", (
        "predicted_rings.csv", "field_checks.json", "analysis_revision.txt", "binary_revision.txt",
    ))
    reference_kind = (reference_run / "COMPLETE").read_text().strip()
    reference_products = {
        "DDO52_FORCE_GRID_COMPLETE": ("resolution_rings.csv", "resolution_gaps.csv", "resolution_summary.json"),
        "DDO52_REFERENCE_BASELINE_COMPLETE": ("baseline_rings.csv", "baseline_gaps.csv"),
    }
    if reference_kind not in reference_products:
        raise ValueError("Expected a completed DDO 52 fixed-source reference")
    rings_name, *companions = reference_products[reference_kind]
    sources = (MAPS / "sources.json", LIGHT, MAPS / "natural_disc_map_code.dat.gz",
               MAPS / "robust_disc_map_code.dat.gz")
    source_paths = {str(Path("provenance/results") / source.relative_to(MAPS.parent)): source
                    for source in sources}
    reference_manifest = checked_products(reference_run, reference_kind,
                                          (rings_name, *companions, "revision.txt", *source_paths))
    for name, source in source_paths.items():
        if sha256(source) != reference_manifest[name]:
            raise ValueError(f"Reference inputs differ from the replay source: {source}")
    archived_light = native_run / "revision/provenance/results" / LIGHT.relative_to(MAPS.parent)
    if sha256(LIGHT) != sha256(archived_light):
        raise ValueError("Compiled run and reference use different stellar photometry")
    with TemporaryDirectory() as tmp:
        expected = Path(tmp)
        setup(expected, json.loads((MAPS / "sources.json").read_text()))
        for weighting in REDUCTIONS:
            for model in MODELS:
                case = Path(weighting) / model
                name = str(case / "inputs.sha256")
                verify_product(native_run, name, native_manifest)
                checksums = dict(
                    (name, digest) for digest, name in
                    (line.split(maxsplit=1) for line in (native_run / name).read_text().splitlines())
                )
                for filename in ("effective.nml", "disc_map_code.dat"):
                    digest = checksums.get(filename)
                    if digest != sha256(expected / case / filename) or digest != sha256(native_run / case / filename):
                        raise ValueError(f"Compiled run input differs from the reference: {case / filename}")

    native = read_profiles(native_run / "predicted_rings.csv", reference=False)
    reference = read_profiles(reference_run / rings_name, reference=True)
    results = compare_profiles(native, reference)
    with output.open("x") as stream:
        json.dump({
            "mesh": 256,
            "scope": "compiled-to-reference agreement at the shared grid and fixed source",
            "binary_revision": (native_run / "binary_revision.txt").read_text().strip(),
            "native_analysis_revision": (native_run / "analysis_revision.txt").read_text().strip(),
            "reference_revision": (reference_run / "revision.txt").read_text().strip(),
            "native_rings_sha256": native_manifest["predicted_rings.csv"],
            "reference_products": reference_kind,
            "reference_rings_sha256": reference_manifest[rings_name],
            "reference_inputs_sha256": {name: reference_manifest[name] for name in source_paths},
            "records": results,
        }, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Run directory or new bridge JSON file")
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--bridge", type=Path, nargs=2, metavar=("COMPILED_RUN", "REFERENCE_RUN"))
    actions.add_argument("--projection", action="store_true", help="Split the local excess with the gradient projector")
    actions.add_argument("--vector-grid", action="store_true",
                         help="Separate mesh and angular sampling effects on the local vector control")
    actions.add_argument("--photometry", action="store_true", help="Hold the mesh fixed and vary stellar light")
    actions.add_argument("--box-sensitivity", action="store_true",
                         help="Keep the physical cell width fixed and enlarge the periodic box")
    actions.add_argument("--external-field", action="store_true",
                         help="Vary the imposed Newtonian field in the QUMOND source")
    actions.add_argument("--geometry", type=Path, metavar="RADIO_DIRECTORY",
                         help="Reproject the H I maps at the alternative literature geometry")
    actions.add_argument("--baseline", action="store_true",
                         help="Calculate the original 256-cubed reference forces without snapshots")
    args = parser.parse_args()
    if args.bridge:
        bridge(*args.bridge, args.output)
    elif args.projection:
        from ddo52_projection import run
        run(args.output, source_inputs(), mass_map)
    elif args.vector_grid:
        from ddo52_vector_grid import run
        run(args.output, source_inputs(), mass_map)
    elif args.photometry:
        photometry_profiles(args.output)
    elif args.box_sensitivity:
        box_profiles(args.output)
    elif args.external_field:
        external_field_profiles(args.output)
    elif args.geometry:
        geometry_profiles(args.output, args.geometry)
    else:
        profiles(args.output, baseline_only=args.baseline)
