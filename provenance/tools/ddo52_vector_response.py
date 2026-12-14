"""Separate scalar, vector and field responses in the reflection-symmetric disc mid-plane."""

import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np

from ddo154_hi_force import write_csv
from ddo52_fixed_field import AZIMUTH_SELECTIONS, PRIMARY, REDUCTIONS, azimuthal_medians, contrast
from ddo52_local_response import scalar_simple, sha256


def local_projection(inward, tangent):
    if inward.shape != tangent.shape or not np.isfinite([inward, tangent]).all():
        raise ValueError("Invalid Newtonian field")
    # In the reflection-symmetric source the mid-plane vertical acceleration vanishes.
    magnitude = np.hypot(inward, tangent)
    radial_fraction = np.divide(inward, magnitude, out=np.zeros_like(magnitude), where=magnitude > 0)
    mask = magnitude > 0
    projected = np.zeros_like(magnitude)
    projected[mask] = scalar_simple(magnitude[mask]) * radial_fraction[mask]
    return projected


def responses(inward, tangent, qumond):
    projected = local_projection(inward, tangent)
    baryons = azimuthal_medians(inward)
    if np.any(baryons <= 0):
        raise ValueError("Scalar control requires positive median inward accelerations")
    scalar = scalar_simple(baryons)
    vector = azimuthal_medians(projected)
    field = azimuthal_medians(qumond)
    for index, selection in enumerate(AZIMUTH_SELECTIONS):
        curves = [values[index] for values in (scalar, vector, field)]
        if not np.all(np.isfinite(curves)) or np.any(np.asarray(curves) <= 0):
            raise ValueError(f"Undefined curvature for {selection}")
        local_c, vector_c, field_c = [contrast(np.asarray(PRIMARY), curve) for curve in curves]
        yield dict(selection=selection, scalar_dex=local_c, vector_dex=vector_c, field_dex=field_c,
                   vector_minus_scalar_dex=vector_c-local_c, field_minus_vector_dex=field_c-vector_c)


def measure(data):
    angles = data["angle_arcsec"]
    selected = np.isin(angles, PRIMARY)
    np.testing.assert_array_equal(angles[selected], PRIMARY)
    np.testing.assert_allclose(data["azimuth_rad"], 2*np.pi*np.arange(64)/64, rtol=1e-14)
    for weighting in REDUCTIONS:
        arrays = []
        for component in ("newtonian_inward", "newtonian_tangent", "qumond_inward"):
            values = data[f"{weighting}_{component}_m_s2"][selected]
            if values.shape != (3, 64) or not np.isfinite(values).all():
                raise ValueError(f"Invalid samples for {component}")
            arrays.append(values)
        for row in responses(*arrays):
            yield dict(weighting=weighting, **row)


def validate(rows, baseline):
    expected = set(product(REDUCTIONS, AZIMUTH_SELECTIONS))
    reference = {}
    for row in baseline:
        if row["solver"] != "lagRamses":
            continue
        key = row["weighting"], row["selection"]
        if key in reference or row["mesh"] != "256":
            raise ValueError(f"Unexpected baseline for {key}")
        reference[key] = row
    if set(reference) != expected or len(rows) != len(expected):
        raise ValueError("Incomplete map or sector coverage")
    for row in rows:
        key = row["weighting"], row["selection"]
        if key not in expected:
            raise ValueError(f"Duplicate or unknown selection {key}")
        expected.remove(key)
        ref = reference[key]
        actual = [row["scalar_dex"], row["field_dex"],
                  row["vector_minus_scalar_dex"] + row["field_minus_vector_dex"]]
        prior = [float(ref[k]) for k in ("simple_dex", "qumond_dex", "field_minus_simple_dex")]
        np.testing.assert_allclose(actual, prior, atol=1e-11, rtol=0, equal_nan=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("forces", type=Path)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if sha256(args.forces) != "56b4f10707359d82dd2486e389eedad18c9c1498ea203ef31d093d6024af595d":
        raise ValueError("Expected the force samples from Grammar 1746240")
    with np.load(args.forces, allow_pickle=False) as data:
        rows = list(measure(data))
    if sha256(args.baseline) != "c7a7d9463acd91a97cf7b650ead0c34bab92bacfb8865f0b37b4bd626c95e630":
        raise ValueError("Expected the curvature table from Grammar 1746239")
    with args.baseline.open() as stream:
        validate(rows, csv.DictReader(stream))
    write_csv(args.output, rows)
