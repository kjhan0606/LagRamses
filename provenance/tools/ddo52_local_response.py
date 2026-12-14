"""Compare DDO 52 field curvature with two scalar radial acceleration laws."""

import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np

from ddo52_fixed_field import A0_CGS, AZIMUTH_SELECTIONS, PRIMARY, REDUCTIONS, contrast
from ngc2403_cpu512_radial_holdout import empirical_rar, sha256

RESULTS = Path(__file__).resolve().parents[1] / "results"
GRID = RESULTS / "ddo52_force_grid_1630196" / "resolution_rings.csv"
SECTORS = RESULTS / "ddo52_fixed_field_1657967" / "primary_azimuthal_sensitivity.csv"
MESHES = (128, 256, 512)
MODELS = ("newtonian", "qumond", "nfw_plus_baryons", "dc14_plus_baryons")


def scalar_simple(gbar):
    """Use the solver's simple nu on positive radial medians in SI units."""
    return gbar * (0.5 + np.sqrt(0.25 + (A0_CGS / 100) / gbar))


def compare(fields):
    if set(fields) != set(MODELS):
        raise ValueError("Incomplete or unexpected DDO 52 force model set")
    for acceleration in fields.values():
        if acceleration.shape != (3,) or not np.all(np.isfinite(acceleration) & (acceleration > 0)):
            raise ValueError("Need three positive radial accelerations for each model")
    gbar = fields["newtonian"]
    laws = dict(fields, empirical=empirical_rar(gbar), simple=scalar_simple(gbar))
    values = {name: contrast(np.asarray(PRIMARY), g) for name, g in laws.items()}
    return {
        **{f"{name}_dex": value for name, value in values.items()},
        "field_minus_simple_dex": values["qumond"] - values["simple"],
        "simple_minus_empirical_dex": values["simple"] - values["empirical"],
        "field_minus_empirical_dex": values["qumond"] - values["empirical"],
    }


def read_inputs(grid, sectors):
    samples = {}
    with grid.open() as stream:
        for row in csv.DictReader(stream):
            angle = float(row["angle_arcsec"])
            if angle not in PRIMARY:
                continue
            key = row["weighting"], int(row["mesh"]), row["model"], angle
            if key in samples:
                raise ValueError(f"Duplicate force sample {key}")
            samples[key] = float(row["g_m_s2"])
    if samples.keys() != set(product(REDUCTIONS, MESHES, MODELS, PRIMARY)):
        raise ValueError("Unexpected grid sample coverage")
    for weighting, mesh in product(REDUCTIONS, MESHES):
        fields = {model: np.array([samples[weighting, mesh, model, a] for a in PRIMARY])
                  for model in MODELS}
        yield "reference", weighting, mesh, "full_ring", fields

    groups = {}
    with sectors.open() as stream:
        for row in csv.DictReader(stream):
            key = row["weighting"], row["selection"]
            fields = groups.setdefault(key, {})
            model = row["model"]
            if model in fields:
                raise ValueError(f"Duplicate {model} for {key}")
            fields[model] = np.array([float(row[f"g_{part}_m_s2"])
                                      for part in ("left", "centre", "right")])
    if groups.keys() != set(product(REDUCTIONS, AZIMUTH_SELECTIONS)):
        raise ValueError("Unexpected compiled sector coverage")
    for (weighting, selection), fields in groups.items():
        yield "lagRamses", weighting, 256, selection, fields


def calculate(grid, sectors):
    rows = []
    shared = {}
    for solver, weighting, mesh, selection, fields in read_inputs(grid, sectors):
        result = compare(fields)
        if mesh == 256 and selection == "full_ring":
            if solver == "reference":
                shared[weighting] = result
            else:
                for key in result:
                    np.testing.assert_allclose(result[key], shared[weighting][key], atol=1e-11, rtol=0)
        rows.append(dict(solver=solver, weighting=weighting, mesh=mesh, selection=selection, **result))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    for path, digest in (
        (GRID, "6c79d836092653cbd9676f395f2605fa1d2711c1264e6a9771c7ebb643d27383"),
        (SECTORS, "4f6205644053ce0f72eb031a7135decfe2c289aa7a8aa76b40225c32ccdc61a0"),
    ):
        if sha256(path) != digest:
            raise ValueError(f"Checksum mismatch for {path}")
    rows = calculate(GRID, SECTORS)
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
