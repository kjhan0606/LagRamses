"""Measure mesh sensitivity of the frozen-radius DDO 52 force predictions."""

import argparse
import json
from pathlib import Path

import numpy as np

from ddo52_fixed_field import (
    A0_CGS, LIGHT, MAPS, MODELS, PRIMARY, REDUCTIONS, UNITS_TIME_S,
    contrast, density_reference, discrete_reference, halo_predictions, ring_accelerations,
)
from ddo154_hi_force import write_csv
from ngc2403_cpu512_radial_holdout import sha256


MESHES = (128, 256, 512)
HALO_COLUMNS = {"nfw": "primary_contrast_dex", "dc14": "dc14_primary_contrast_dex"}


def gap_rows(weighting, by_mesh):
    for halo_key, column in HALO_COLUMNS.items():
        scenarios = [by_mesh[mesh]["halos"] for mesh in MESHES]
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
            gap = [by_mesh[mesh]["qumond"] - value for mesh, value in zip(MESHES, halo_contrasts)]
            span = max(gap) - min(gap)
            yield dict(
                weighting=weighting, halo=halo_key,
                stellar_offset_dex=identity[0], concentration_offset_dex=identity[1],
                gap_128_dex=gap[0], gap_256_dex=gap[1], gap_512_dex=gap[2],
                coarse_difference_dex=gap[1] - gap[0], fine_difference_dex=gap[2] - gap[1],
                three_grid_span_dex=span,
                same_sign=bool(min(gap) > 0 or max(gap) < 0),
            )


def profiles(output):
    metadata = json.loads((MAPS / "sources.json").read_text())
    source = metadata["source"]
    light = json.loads(LIGHT.read_text())
    angles = np.asarray(light["ring_centers_arcsec"])
    np.testing.assert_array_equal(angles, np.arange(9, 109, 9))
    radii = angles * light["kpc_per_arcsec"]
    primary = np.flatnonzero(np.isin(angles, PRIMARY))
    stellar_mass = light["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
    a0_code = A0_CGS * UNITS_TIME_S**2 / source["unit_length_cm"]

    rings, gaps = [], []
    for weighting in REDUCTIONS:
        gas = metadata["gas"][weighting]
        path = MAPS / f"{weighting}_disc_map_code.dat.gz"
        if sha256(path) != gas["packed_map_sha256"]:
            raise ValueError(f"Unexpected prepared mass map {path}")
        masses = [metadata["stars"]["mass_msun"], gas["gas_mass_with_helium_msun"]]
        by_mesh = {}
        for mesh in MESHES:
            density = density_reference(path, source, mesh, masses)
            forces = discrete_reference(density, 1 / mesh, a0_code)
            radial = {
                model: ring_accelerations(force, radii, source)[0][0]
                for model, force in zip(MODELS, forces, strict=True)
            }
            del density, forces
            nominal, scenarios, _ = halo_predictions(radii, primary, stellar_mass, radial["newtonian"], weighting)
            q = contrast(radii[primary], radial["qumond"][primary])
            if q is None:
                raise ValueError("Expected positive radial QUMOND acceleration on the primary triplet")
            by_mesh[mesh] = dict(qumond=q, halos=scenarios)
            for model, acceleration in (radial | nominal).items():
                for angle, radius, value in zip(angles, radii, acceleration, strict=True):
                    rings.append(dict(weighting=weighting, mesh=mesh, angle_arcsec=angle,
                                      radius_kpc=radius, model=model, g_m_s2=value))
            print(f"{weighting} {mesh} QUMOND contrast {q:.10g} dex", flush=True)
        gaps.extend(gap_rows(weighting, by_mesh))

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
        "scope": "periodic reference, fixed source and halo family, no observed velocities",
    }, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path)
    profiles(parser.parse_args().output_directory)
