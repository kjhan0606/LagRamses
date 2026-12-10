#!/usr/bin/env python3
"""Measure resolved gas and dust mass columns on six rays from selected stars.

The input is a completed native periodic unit-box HDF5 checkpoint with
carbon_olivine_2size_v1 dust. Use a small list of stars. The measurement
integrates leaf-cell densities and returns columns in g/cm².
"""

from argparse import ArgumentParser
import json
from pathlib import Path

import h5py
import numpy as np

from read_native_stellar_catalogue import _HDF5_RE, _hdf5_scalar, _read_info

KPC_CM = 3.0856775814913673e21
DUST_BINS = ("carbon_small", "carbon_large", "olivine_small", "olivine_large")
FIELDS = ("gas", "dust_total", *DUST_BINS)
DIRECTIONS = [(axis, sign) for axis in range(3) for sign in (-1, 1)]
OCTANT_OFFSETS = ((np.arange(8)[:, None] >> np.arange(3)) & 1) - 0.5


def wrap(relative):
    return (relative + 0.5) % 1.0 - 0.5


def measure(checkpoint: Path, star_ids: list[int], proper_kpc: float) -> dict:
    checkpoint = checkpoint.resolve()
    tag = _HDF5_RE.fullmatch(checkpoint.name)
    marker = checkpoint.parent / "COMPLETE"
    if tag is None or not marker.is_file() or marker.read_text().strip() != tag[1]:
        raise ValueError("expected a completed native HDF5 checkpoint")
    units = _read_info(checkpoint.parent / f"info_{tag[1]}.txt")
    unit_l, unit_d = units["unit_l"], units["unit_d"]
    if not np.isfinite([unit_l, unit_d]).all():
        raise ValueError("checkpoint length and density units must be finite")
    length = proper_kpc * KPC_CM / unit_l
    if not 0 < length <= 0.5:
        raise ValueError("ray length must be positive and at most half the proper box length")
    if not star_ids or len(set(star_ids)) != len(star_ids):
        raise ValueError("supply one or more distinct stellar IDs")

    totals = np.zeros((len(star_ids), len(DIRECTIONS), len(FIELDS)))
    traced = np.zeros(totals.shape[:2])
    with h5py.File(checkpoint, "r") as handle:
        header = handle["header"]
        aexp = _hdf5_scalar(header, "aexp", "f")
        if (_hdf5_scalar(header, "ndim", "iu") != 3
                or _hdf5_scalar(header, "boxlen", "f") != 1
                or not np.isclose(aexp, units["aexp"], rtol=1e-12, atol=1e-14)):
            raise ValueError("expected a three-dimensional unit box with matching info metadata")

        # Native identity stores the first bin index before shock and fresh fields.
        sizes = np.asarray(header.attrs.get("dust_size_values", [])).ravel()
        dust = _hdf5_scalar(header, "dust_mass_field_index", "iu")
        nvar = _hdf5_scalar(header, "nvar", "iu")
        if (sizes.size != 16 or sizes[0] != 1 or dust <= 1 or dust + 7 > nvar
                or sizes[-3] != dust + 4 or "dust_iron_electric_comparison" in header.attrs
                or "dust_pah_absolute_comparison" in header.attrs
                or "dust_pah_absolute_comparison" in header):
            raise ValueError("unsupported carbon/olivine two-size dust layout")
        fields = (1, dust, *range(dust + 4, dust + 8))

        particles = handle["particles"]
        ids = particles["identity"][...]
        stellar = particles["ptypep"][...] == 1
        indices = []
        for star_id in star_ids:
            matches = np.flatnonzero(stellar & (ids == star_id))
            if matches.size != 1:
                raise ValueError(f"stellar ID {star_id} has {matches.size} matches")
            indices.append(int(matches[0]))
        positions = np.array([[particles[f"x_{axis}"][index] for axis in (1, 2, 3)]
                              for index in indices])
        if not np.isfinite(positions).all() or not np.all((0 <= positions) & (positions <= 1)):
            raise ValueError("stellar position is outside the native unit box")

        amr = handle["amr"]
        lo = _hdf5_scalar(header, "levelmin", "iu")
        hi = _hdf5_scalar(amr, "nlevelmax_file", "iu")
        for level in range(lo, hi + 1):
            mesh = amr[f"level_{level}"]
            hydro = handle[f"hydro/level_{level}"]
            centers = np.stack([mesh[f"xg_{axis}"][...] for axis in (1, 2, 3)], axis=1)
            leaf = mesh["son_flag"][...].reshape(-1, 8) == 0
            density = np.stack([hydro[f"uold_{field}"][...].reshape(-1, 8)
                                for field in fields], axis=-1)
            dx = 2.0 ** -level
            for s, position in enumerate(positions):
                relative = wrap(centers - position)
                for j, (axis, sign) in enumerate(DIRECTIONS):
                    transverse = [a for a in range(3) if a != axis]
                    parents = np.all(np.abs(relative[:, transverse]) <= dx, axis=1)
                    cells = wrap(relative[parents, None, :] + dx * OCTANT_OFFSETS)
                    across = cells[..., transverse]
                    on_ray = np.all((-dx / 2 < across) & (across <= dx / 2), axis=-1)
                    selected = on_ray & leaf[parents]
                    distance = sign * cells[..., axis][selected]
                    # The +1 image accounts for cells straddling the half-box plane.
                    images = distance[:, None] + np.array([0, 1])
                    segments = np.maximum(0, np.minimum(images + dx / 2, length)
                                          - np.maximum(images - dx / 2, 0)).sum(axis=1)
                    hit = segments > 0
                    values = density[parents][selected][hit]
                    if not np.isfinite(values).all() or np.any(values < 0) or np.any(values[:, 0] == 0):
                        raise ValueError(f"invalid density on ray from star {star_ids[s]} at level {level}")
                    traced[s, j] += segments.sum()
                    totals[s, j] += segments[hit] @ values

    if not np.allclose(traced, length, rtol=1e-12, atol=5e-15):
        raise ValueError("leaf-cell ray segments do not cover the requested path")
    totals *= unit_d * unit_l
    if not np.allclose(totals[..., 1], totals[..., 2:].sum(axis=-1), rtol=1e-10, atol=0):
        raise ValueError("the four dust bin columns disagree with the stored total dust column")
    return {
        "checkpoint": str(checkpoint),
        "aexp": aexp,
        "path_proper_kpc": proper_kpc,
        "rays": [
            {"star_id": star_id, "axis": "xyz"[axis], "sign": sign,
             "mass_column_g_cm2": dict(zip(FIELDS, totals[s, j].tolist()))}
            for s, star_id in enumerate(star_ids)
            for j, (axis, sign) in enumerate(DIRECTIONS)
        ],
    }


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("--star-id", action="append", required=True, type=int)
    parser.add_argument("--length-kpc", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    try:
        result = measure(args.checkpoint, args.star_id, args.length_kpc)
        serialized = json.dumps(result, indent=2, allow_nan=False)
        with args.output.open("x") as stream:
            stream.write(serialized + "\n")
    except (KeyError, OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
