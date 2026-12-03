"""Stage and audit prospective fixed-field predictions for DDO 52."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path
import shutil
from string import Template

import numpy as np

from analyze_qumond_spherical_reference import A0_CGS, MSUN_G, UNITS_TIME_S, discrete_reference, read_uniform_snapshot
from analyze_qumond_source_diagnostic import parse_log
from ddo154_fixed_field import GRID_CAPACITY, KPC_CM, MODELS, check_units, disc_plane_force_components
from ddo154_hi_force import write_csv
from ngc2403_cpu512_radial_holdout import M_PER_KPC, sha256
from ngc2403_external_halo import dm_v2, halo_parameters
from ngc2403_radial_contrast import contrast_weights


TOOLS = Path(__file__).resolve().parent
RESULTS = TOOLS.parent / "results"
MAPS = RESULTS / "ddo52_disc_map_20261203"
LIGHT = RESULTS / "ddo52_stellar_source_20261203/summary.json"
REDUCTIONS = ("natural", "robust")
LEVEL = 8
PRIMARY = (36, 72, 108)  # arcsec, one third, two thirds and all of the kinematic extent


def setup(root, meta):
    source = meta["source"]
    template = Template((TOOLS / "ddo154_fixed_field.nml.in").read_text())
    heights = np.array(source["exponential_heights_kpc"]) / source["box_kpc"]
    for weighting in REDUCTIONS:
        archive = MAPS / f"{weighting}_disc_map_code.dat.gz"
        if sha256(archive) != meta["gas"][weighting]["packed_map_sha256"]:
            raise ValueError(f"Unexpected DDO 52 map for {weighting}")
        for model in MODELS:
            case = root / weighting / model
            case.mkdir(parents=True)
            with gzip.open(archive, "rb") as packed, (case / "disc_map_code.dat").open("xb") as unpacked:
                shutil.copyfileobj(packed, unpacked)
            effective = template.substitute(mond=".true." if model == "qumond" else ".false.",
                gravity_type=source["gravity_type"], profiles=",".join(format(v, ".17e") for v in heights),
                level=LEVEL, ngridtot=GRID_CAPACITY[LEVEL], unit_length=source["unit_length_cm"],
                unit_density=source["unit_density_g_cm3"], unit_time=UNITS_TIME_S, external_field="0.0,0.0,0.0")
            (case / "effective.nml").write_text(effective)


def density_reference(path, source, cells, masses):
    """Average the piecewise constant map by rectangle intersections on each horizontal axis."""
    with path.open() as stream:
        if stream.readline().strip() != "LAGRAMSES_DISC_MAP_V1":
            raise ValueError("Unexpected map version")
        n, step = stream.readline().split()
        n, step = int(n), float(step)
        if n != source["pixels_per_axis"] or step != source["step_kpc"]/source["box_kpc"]:
            raise ValueError("Map geometry disagrees with manifest")
        surface = np.loadtxt(stream).reshape(n, n, 2)
    dx = 1 / cells
    edges = (np.arange(cells + 1) - cells/2) * dx
    pixel_edges = (np.arange(n + 1) - n/2) * step
    overlap = np.maximum(0, np.minimum(edges[1:, None], pixel_edges[None, 1:]) -
                         np.maximum(edges[:-1, None], pixel_edges[None, :-1])) / dx
    unit_mass = source["unit_density_g_cm3"] * source["unit_length_cm"]**3 / MSUN_G
    density = np.zeros((cells, cells, cells))
    mid_z = (edges[1:] + edges[:-1])/2
    for component, h in enumerate(source["exponential_heights_kpc"]):
        height = h / source["box_kpc"]
        vertical = np.exp(-(np.abs(mid_z)-dx/2)/height)*(-np.expm1(-dx/height))/(2*dx)
        # Input row order [y,x] becomes snapshot order [x,y,z].
        sigma = overlap @ surface[:, :, component].T @ overlap.T
        mass = sigma.sum()*dx**2 * vertical.sum()*dx * unit_mass
        np.testing.assert_allclose(mass, masses[component]*(-np.expm1(-.5/height)), rtol=1e-11)
        density += sigma[:, :, None] * vertical
    return density


def ring_accelerations(force, radii, source):
    inward, tangential = disc_plane_force_components(force, radii, source)
    to_si = source["unit_length_cm"] / (100 * UNITS_TIME_S**2)
    radial = np.median(inward, axis=1) * to_si
    return radial, np.std(inward, axis=1) * to_si, np.sqrt((tangential**2).mean(axis=1)) * to_si


def contrast(radii, accel):
    if np.any(accel <= 0):
        return None
    _, weights = contrast_weights(np.log10(radii), 1)
    return float(weights[0] @ np.log10(accel))


def predictions(root, meta):
    source = meta["source"]
    light = json.loads(LIGHT.read_text())
    angles = np.asarray(light["ring_centers_arcsec"])
    np.testing.assert_array_equal(angles, np.arange(9, 109, 9))
    r = angles * light["kpc_per_arcsec"]
    np.testing.assert_allclose(r[-1], meta["geometry"]["last_ring_kpc"], rtol=1e-12)
    primary = [int(np.flatnonzero(angles == a).item()) for a in PRIMARY]
    stellar = light["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
    cells = 2**LEVEL
    a0_code = A0_CGS * UNITS_TIME_S**2 / source["unit_length_cm"]
    rings, scenarios, features, diagnostics = [], [], [], {}
    for weighting in REDUCTIONS:
        pair = root / weighting
        maps = [pair / model / "disc_map_code.dat" for model in MODELS]
        if sha256(maps[0]) != sha256(maps[1]):
            raise ValueError("Case maps differ")
        density = density_reference(maps[0], source, cells, [meta["stars"]["mass_msun"],
                                    meta["gas"][weighting]["gas_mass_with_helium_msun"]])
        refs = discrete_reference(density, 1/cells, a0_code)
        del density
        fields, scatter = {}, {}
        for model, reference in zip(MODELS, refs):
            out = pair / model / "output_00001"
            check_units(out, source)
            force, positions, box, mesh = read_uniform_snapshot(out / "data_00001.h5")
            del positions
            if (box, mesh) != (1, cells):
                raise ValueError(f"Unexpected {weighting} {model} grid")
            error = np.linalg.norm(force-reference)/np.linalg.norm(reference)
            if not np.isfinite(error) or error > 1e-6:
                raise ValueError(f"{weighting} {model} force differs from the discrete reference: {error}")
            radial, radial_std, tangential_rms = ring_accelerations(force, r, source)
            del force
            fields[model] = radial
            scatter[model] = radial_std, tangential_rms
            record = dict(discrete_force_relative_l2=error)
            if model == "qumond":
                records, _, _ = parse_log((pair/model/"run.log").read_text(), allow_source_only=True)
                if not records or any(
                    d["cells"] != cells**3 or d["updated_cells"] != cells**3 or d["skipped_cells"] or
                    d["missing_face_links"] or not d["fields"]["phantom_source"]["rms"] > 0 for d in records
                ):
                    raise ValueError("Incomplete phantom-density source in " + weighting)
                record["source_calls"] = len(records)
            diagnostics[f"{weighting}/{model}"] = record
        del refs, reference

        # The sphere contributes the same inward acceleration at every azimuth of a ring.
        for ds, dc in product((-.15, 0., .15), (-.11, 0., .11)):
            m200, r200, c200 = halo_parameters(stellar, ds, dc)
            halo = dm_v2(r, m200, r200, c200) * 1e6 / (r*M_PER_KPC)
            total = fields["newtonian"] + halo
            scenarios.append(dict(weighting=weighting, stellar_offset_dex=ds, concentration_offset_dex=dc,
                m200c_msun=m200, r200c_kpc=r200, c200=c200, primary_contrast_dex=contrast(r[primary],total[primary]),
                g_outer_m_s2=total[-1]))
            if ds == dc == 0:
                fields["nfw_plus_baryons"] = total
        for model, radial in fields.items():
            for i, acceleration in enumerate(radial):
                base = model if model in MODELS else "newtonian"
                rings.append(dict(weighting=weighting, model=model, angle_arcsec=angles[i], radius_kpc=r[i],
                    g_radial_m_s2=acceleration, force_equivalent_km_s=(np.sqrt(acceleration*r[i]*M_PER_KPC)/1000
                    if acceleration > 0 else None), g_radial_std_m_s2=scatter[base][0][i],
                    g_tangential_rms_m_s2=scatter[base][1][i]))
            for stride in (1, 2, 4):
                triplets, _ = contrast_weights(np.log10(r), stride)
                for t in triplets:
                    if r[t[0]] < 1:
                        continue
                    features.append(dict(weighting=weighting, model=model,
                        left_arcsec=angles[t[0]], centre_arcsec=angles[t[1]], right_arcsec=angles[t[2]],
                        primary=tuple(angles[t]) == PRIMARY, contrast_dex=contrast(r[t], radial[t])))
    write_csv(root / "predicted_rings.csv", rings)
    write_csv(root / "halo_sensitivity.csv", scenarios)
    write_csv(root / "predicted_features.csv", features)
    (root / "field_checks.json").write_text(json.dumps(diagnostics, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "analyze"))
    parser.add_argument("run_directory", type=Path)
    args = parser.parse_args()
    metadata = json.loads((MAPS / "sources.json").read_text())
    if args.action == "stage":
        setup(args.run_directory, metadata)
    else:
        predictions(args.run_directory, metadata)
