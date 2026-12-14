"""Sample the archived DDO 52 fields across the emitting disc for H I mocks."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from analyze_qumond_spherical_reference import UNITS_TIME_S, read_uniform_gravity_fields
from ddo154_compare_baryon_sources import verify_product
from ddo154_fixed_field import MODELS, check_units, disc_plane_force_components
from ddo154_hi_force import write_csv
from ddo52_fixed_field import LEVEL, LIGHT, MAPS, PRIMARY, REDUCTIONS, RESULTS, halo_predictions
from ddo52_local_response import scalar_simple
from ngc2403_cpu512_radial_holdout import M_PER_KPC, empirical_rar

ARCHIVE = RESULTS / "ddo52_fixed_field_1657967"


def sampling(light, metadata):
    # Half the ring spacing preserves the original ring centres and both edges.
    spacing = 4.5
    scale = light["kpc_per_arcsec"]
    outer = max(metadata["gas"][w]["largest_native_radius_kpc"] for w in REDUCTIONS)
    count = int(np.ceil(outer / (spacing * scale))) + 1
    angles = spacing * np.arange(1, count + 1)
    radii = angles * scale
    if radii[-1] <= outer or not np.isin(light["ring_centers_arcsec"], angles).all():
        raise ValueError("Incomplete angular coverage of the source or published rings")
    return angles, radii


def sample_snapshot(root, manifest, weighting, model, radii, source):
    name = f"{weighting}/{model}/output_00001/data_00001.h5"
    verify_product(root, name, manifest)
    snapshot = root / name
    check_units(snapshot.parent, source)
    force, _, box, mesh = read_uniform_gravity_fields(snapshot, ("f_1", "f_2", "f_3"))
    if (box, mesh) != (1, 2**LEVEL):
        raise ValueError(f"Unexpected grid in {snapshot}")
    inward, tangent = disc_plane_force_components(force, radii, source)
    factor = source["unit_length_cm"] / (100 * UNITS_TIME_S**2)
    if not np.isfinite(inward).all() or not np.isfinite(tangent).all():
        raise ValueError(f"Invalid force samples in {snapshot}")
    return inward * factor, tangent * factor


def profiles(angles, radii, medians, weighting, stellar):
    primary = np.flatnonzero(np.isin(angles, PRIMARY))
    np.testing.assert_array_equal(angles[primary], PRIMARY)
    gbar = medians["newtonian"]
    halos, _, rvir = halo_predictions(radii, primary, stellar, gbar, weighting)
    positive = gbar > 0
    fields = {**medians, **halos}
    for name, law in (("simple", scalar_simple), ("empirical", empirical_rar)):
        values = np.full_like(gbar, np.nan)
        values[positive] = law(gbar[positive])
        fields[name] = values
    for model, values in fields.items():
        for angle, radius, acceleration in zip(angles, radii, values, strict=True):
            calibrated = model != "dc14_plus_baryons" or 0.01 * rvir < radius < rvir
            valid = np.isfinite(acceleration) and acceleration > 0 and calibrated
            yield dict(weighting=weighting, model=model, angle_arcsec=angle, radius_kpc=radius,
                       g_radial_m_s2=acceleration if np.isfinite(acceleration) else None,
                       force_equivalent_km_s=np.sqrt(acceleration * radius * M_PER_KPC) / 1000
                       if valid else None, within_model_range=bool(calibrated))


def check_overlap(rows, reference):
    def key(row):
        return row["weighting"], row["model"], float(row["angle_arcsec"])

    values = {key(row): row["g_radial_m_s2"] for row in rows}
    if len(values) != len(rows):
        raise ValueError("Duplicate sampled ring")
    seen = set()
    for old in reference:
        index = key(old)
        if index in seen:
            raise ValueError("Duplicate archived ring")
        seen.add(index)
        np.testing.assert_allclose(values[index], float(old["g_radial_m_s2"]), rtol=1e-11, atol=0)
    expected = {(w, m, a) for w in REDUCTIONS for m in (*MODELS, "nfw_plus_baryons", "dc14_plus_baryons")
                for a in range(9, 109, 9)}
    if seen != expected:
        raise ValueError("Incomplete archived ring set")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    manifest = {}
    for line in (ARCHIVE / "results.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        manifest[name] = digest
    verify_product(ARCHIVE, "predicted_rings.csv", manifest)
    light = json.loads(LIGHT.read_text())
    metadata = json.loads((MAPS / "sources.json").read_text())
    stellar = light["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
    angles, radii = sampling(light, metadata)
    samples = dict(angle_arcsec=angles, radius_kpc=radii)
    rows = []
    for weighting in REDUCTIONS:
        medians = {}
        for model in MODELS:
            inward, tangent = sample_snapshot(args.run, manifest, weighting, model, radii, metadata["source"])
            samples[f"{weighting}_{model}_inward_m_s2"] = inward
            samples[f"{weighting}_{model}_tangent_m_s2"] = tangent
            medians[model] = np.median(inward, axis=1)
        rows.extend(profiles(angles, radii, medians, weighting, stellar))
    samples["azimuth_rad"] = np.arange(inward.shape[1]) * (2 * np.pi / inward.shape[1])
    with (ARCHIVE / "predicted_rings.csv").open() as stream:
        check_overlap(rows, csv.DictReader(stream))
    args.output.mkdir()
    write_csv(args.output / "profiles.csv", rows)
    np.savez_compressed(args.output / "forces.npz", **samples)


if __name__ == "__main__":
    main()
