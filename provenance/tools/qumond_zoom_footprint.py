"""Compare the spatial refinement footprint in two matched QUMOND box runs."""

import argparse
from pathlib import Path
import sys

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import cell_keys, read_grid_keys, verify_nested_mesh


def initial_oct_keys(initial_paths, base_level):
    parts = [np.loadtxt(path, usecols=(1, 2, 3, 4), ndmin=2) for path in initial_paths]
    data = np.concatenate(parts)
    levels = data[:, 0].astype(int)
    position = data[:, 1:]
    if not np.isfinite(data).all() or np.any((position < 0) | (position >= 1)):
        raise ValueError("Invalid initial leaf coordinates or levels")
    if np.any(levels != data[:, 0]) or np.any(levels < base_level):
        raise ValueError("Unexpected initial leaf levels")
    if not np.isclose(np.sum(8.0 ** -levels), 1.0, rtol=0., atol=1e-12):
        raise ValueError("Initial leaves do not cover one box volume")
    for level in range(base_level, levels.max() + 1):
        nside = 2 ** (level - 1)
        cells = np.floor(position[levels >= level] * nside).astype(np.int64)
        yield level, np.unique(cell_keys(cells, nside))


def snapshot_oct_keys(handle, base_level):
    levels = sorted(int(name.split("_")[-1]) for name in handle["amr"] if name.startswith("level_"))
    for level in levels:
        if level >= base_level:
            keys, _ = read_grid_keys(handle, level)
            if level > base_level:
                verify_nested_mesh(handle, level, keys)
            yield level, keys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-level", type=int, default=3)
    parser.add_argument("--initial", type=Path, nargs="+", required=True)
    parser.add_argument("--mass-cut", type=Path, required=True)
    parser.add_argument("--tracer", type=Path, required=True)
    args = parser.parse_args()

    original = dict(initial_oct_keys(args.initial, args.base_level))
    with h5py.File(args.mass_cut, "r") as mass, h5py.File(args.tracer, "r") as tracer:
        for field in ("aexp", "nstep_coarse"):
            np.testing.assert_allclose(mass["header"].attrs[field], tracer["header"].attrs[field],
                                       rtol=0., atol=1e-12)
        mass_keys = dict(snapshot_oct_keys(mass, args.base_level))
        tracer_keys = dict(snapshot_oct_keys(tracer, args.base_level))

    empty = np.array([], dtype=np.int64)
    print("level\tinitial\tmass_cut\ttracer\tinitial_held_mass_cut\tinitial_held_tracer\tshared")
    for level in sorted(original.keys() | mass_keys.keys() | tracer_keys.keys()):
        initial = original.get(level, empty)
        mass = mass_keys.get(level, empty)
        tracer = tracer_keys.get(level, empty)
        common = [np.intersect1d(a, b, assume_unique=True).size
                  for a, b in ((initial, mass), (initial, tracer), (mass, tracer))]
        print(level, initial.size, mass.size, tracer.size, *common, sep="\t", file=sys.stdout)


if __name__ == "__main__":
    main()
