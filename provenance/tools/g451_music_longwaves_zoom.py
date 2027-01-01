"""Verify how a band-limited QUMOND realization propagates through the G451 zoom."""

import argparse
import json
from pathlib import Path
import struct

import numpy as np

from g451_grafic_cutoff import GAS, fields, stage, compare as compare_levels
from g451_music_longwaves import KMAX, MODE_RADIUS, spectral_error
from zoom_target_grids import config


GAS_FIELDS = GAS[:4]


def prepare(source, output):
    deck = config(source)
    setup = deck["setup"]
    if (int(setup["levelmin"]) != 8 or int(setup["levelmax"]) != 13 or
            not deck["random"].getboolean("restart") or "transfer_kmax_hmpc" in setup or
            not deck["output"].getboolean("grafic_gas_only")):
        raise ValueError("Expected the verified full-spectrum G451 QUMOND zoom deck")
    setup["transfer_kmax_hmpc"] = format(KMAX, ".17g")
    with output.open("x") as stream:
        deck.write(stream)


def box_modes():
    limits = np.arange(-MODE_RADIUS, MODE_RADIUS + 1)
    xyz = np.stack(np.meshgrid(limits, limits, limits, indexing="ij"), axis=-1).reshape(-1, 3)
    return xyz[np.sum(xyz**2, axis=-1) <= MODE_RADIUS**2]


def root_coefficients(root, modes):
    z, y, x = modes[:, ::-1].T
    coefficients = []
    for name in GAS_FIELDS:
        volume = np.asarray(root[name], dtype=np.float64)
        transform = np.fft.fftn(volume, axes=(0, 1, 2), norm="forward")
        coefficients.append(transform[z, y, x])
    return np.column_stack(coefficients)


def evaluate_modes(modes, coefficients, points):
    predictions = np.empty((len(points), coefficients.shape[1]))
    for first in range(0, len(points), 128):
        block = slice(first, first + 128)
        phase = points[block] @ modes.T
        predictions[block] = (np.exp(2j * np.pi * phase) @ coefficients).real
    return predictions


def leaf_samples(mask):
    """Sample marked interiors on a fixed Cartesian stencil."""
    stride = tuple(np.unique(np.linspace(1, n - 2, 21, dtype=int)) for n in mask.shape)
    candidates = np.stack(np.meshgrid(*stride, indexing="ij"), axis=-1).reshape(-1, 3)
    keep = np.ones(len(candidates), dtype=bool)
    for offset in ((0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
        keep &= mask[tuple((candidates + offset).T)] == 1.0
    return candidates[keep]


def within_level(folder, root_header, modes, coefficients):
    header, grid = fields(folder, (*GAS_FIELDS, "ic_refmap"))
    dims = struct.unpack("<3i9f", header)
    root = struct.unpack("<3i9f", root_header)
    if dims[7:] != root[7:]:
        raise ValueError(f"Different cosmology or epoch in {folder}")
    points = leaf_samples(grid["ic_refmap"])
    if len(points) < 20:
        return {"interior_samples": len(points), "measured": False}
    physical_xyz = np.array(dims[4:7]) + dims[3] * (points[:, ::-1] + .5)
    coordinates = ((physical_xyz - np.array(root[4:7])) / root[3] - .5) / np.array(root[:3])
    ideal = evaluate_modes(modes, coefficients, coordinates)
    where = tuple(points.T)
    observed = np.column_stack([grid[name][where] for name in GAS_FIELDS]).astype(np.float64)
    centered = coordinates - coordinates.mean(axis=0)
    affine = np.column_stack((np.ones(len(points)), centered))
    trend = affine @ np.linalg.lstsq(affine, np.column_stack((ideal, observed)), rcond=None)[0]
    ideal_local = ideal - trend[:, :len(GAS_FIELDS)]
    observed_local = observed - trend[:, len(GAS_FIELDS):]

    def rms(values):
        return np.sqrt(np.mean(values**2, axis=0))

    baseline = rms(ideal - ideal.mean(axis=0))
    local_baseline = rms(ideal_local)
    error = rms(observed - ideal)
    local_error = rms(observed_local - ideal_local)
    if min(baseline.min(), local_baseline.min()) <= 0.0 or not np.isfinite(observed).all():
        raise ValueError(f"Invalid reconstructed mode signal in {folder}")
    return {
        "interior_samples": len(points),
        "measured": True,
        "fields": {
            name: {
                "absolute_rms_error": float(error[index]),
                "error_over_region_rms_signal": float(error[index] / baseline[index]),
                "error_over_detrended_signal": float(local_error[index] / local_baseline[index]),
            }
            for index, name in enumerate(GAS_FIELDS)
        },
    }


def audit(reference, filtered, l12_view):
    root = "level_008"
    full_header, full = fields(reference / root, GAS_FIELDS)
    cut_header, long = fields(filtered / root, GAS_FIELDS)
    if cut_header != full_header:
        raise ValueError("The two zooms must have the same G451 base header")
    base_modes = {name: spectral_error(full[name], long[name], MODE_RADIUS) for name in GAS_FIELDS}
    modes = box_modes()
    coefficients = root_coefficients(long, modes)
    fine = {str(level): within_level(filtered / f"level_{level:03}", cut_header, modes, coefficients)
            for level in range(9, 14)}
    if not fine["13"]["measured"]:
        raise ValueError("The L13 comparison requires marked interior samples")
    l12 = stage(filtered, l12_view, "q")
    return {
        "cutoff_h_per_mpc": KMAX,
        "base_modes_from_the_nested_calculations": base_modes,
        "reconstruction_on_marked_fine_cells": fine,
        "l12_initial_condition_view": l12,
        "l12_l13_restriction": compare_levels(filtered),
        "fine_reconstruction": "Periodic low modes from the filtered base fields evaluated at each recorded cell centre.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    deck = sub.add_parser("prepare")
    deck.add_argument("source", type=Path)
    deck.add_argument("output", type=Path)
    verify = sub.add_parser("audit")
    verify.add_argument("reference", type=Path)
    verify.add_argument("filtered", type=Path)
    verify.add_argument("l12_view", type=Path)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.source, args.output)
    else:
        print(json.dumps(audit(args.reference, args.filtered, args.l12_view), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
