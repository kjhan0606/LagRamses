#!/usr/bin/env python3
"""Measure finest GRAFIC mask coverage of the Group 434 parent trace."""

import argparse
import hashlib
from itertools import product
import json
from pathlib import Path
import re
import struct

import h5py
import numpy as np


BASE_N = 256
FINE_N = 4096
CHILD_WIDTH = FINE_N // BASE_N
CHILDREN = CHILD_WIDTH**3


def verify(path, expected):
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    if digest != expected:
        raise ValueError(f'archived checksum differs for {path}')


def read_finest_mask(path):
    with path.open('rb') as stream:
        start, nx, ny, nz, dx, x0, y0, z0, a, om, ol, h0, ob, end = struct.unpack(
            '<i3i9fi', stream.read(56)
        )
    shape = np.array([nx, ny, nz])
    origin = np.array([x0, y0, z0]) / dx
    offset = np.rint(origin).astype(int)
    nbytes = nx * ny * 4
    if (start != 48 or end != 48 or np.any(shape <= 0) or np.any(offset < 0)
            or np.any(offset + shape > FINE_N) or not np.allclose(origin, offset, rtol=0, atol=1e-3)
            or path.stat().st_size != 56 + nz * (nbytes + 8)
            or not np.allclose([a, om, ol, h0, ob], [0.02, .315, .685, 67.36, .0493017], rtol=1e-6)):
        raise ValueError('unexpected level-12 GRAFIC header')

    data = np.memmap(path, dtype='u1', mode='r')
    markers = np.ndarray((nz, 2), dtype='<i4', buffer=data, offset=56, strides=(nbytes + 8, nbytes + 4))
    if not np.all(markers == nbytes):
        raise ValueError('invalid GRAFIC plane record markers')
    mask = np.ndarray((nz, ny, nx), dtype='<f4', buffer=data, offset=60, strides=(nbytes + 8, nx * 4, 4))
    cdm_mass = (om - ob) * 2.77536627e11 * (h0 / 100)**2 * dx**3
    return mask, offset, cdm_mass


def coverage(mask, offset, cells):
    counts = np.zeros(len(cells), dtype=np.int64)
    starts = cells * CHILD_WIDTH - offset
    stops = np.minimum(starts + CHILD_WIDTH, mask.shape[::-1])
    for i, (lo, hi) in enumerate(zip(np.maximum(starts, 0), stops)):
        if np.any(lo >= hi):
            continue
        x, y, z = lo
        end_x, end_y, end_z = hi
        patch = mask[z:end_z, y:end_y, x:end_x]
        if not np.all((patch == 0) | (patch == 1)):
            raise ValueError('non-binary finest mask near the trace')
        counts[i] = np.count_nonzero(patch)
    return counts


def summarize(counts):
    return {
        'parent_cells': len(counts),
        'fully_marked_parent_cells': int(np.count_nonzero(counts == CHILDREN)),
        'partially_marked_parent_cells': int(np.count_nonzero((counts > 0) & (counts < CHILDREN))),
        'unmarked_parent_cells': int(np.count_nonzero(counts == 0)),
        'marked_finest_cells': int(counts.sum()),
        'possible_finest_cells': len(counts) * CHILDREN,
        'finest_marked_volume_fraction': float(counts.mean() / CHILDREN),
    }


def parent_distances(snapshot, row_map, ids, center):
    map_ids = np.load(row_map, mmap_mode='r', allow_pickle=False)
    rows = np.flatnonzero(np.isin(map_ids, ids))
    with h5py.File(snapshot, 'r') as handle:
        attrs = handle['header'].attrs
        a, box, box_h, h0 = [float(np.asarray(attrs[name]).item()) for name in ('aexp', 'boxlen', 'boxlen_ini', 'h0')]
        particles = handle['particles']
        id_field = particles['identity']
        if len(map_ids) != len(id_field) or len(id_field) != BASE_N**3 or not np.allclose(
            [a, box, box_h, h0], [1, 1, 25, 67.36], rtol=1e-6, atol=0
        ):
            raise ValueError('unexpected parent snapshot')
        snapshot_ids = id_field[rows]
        order = np.argsort(snapshot_ids)
        if not np.array_equal(snapshot_ids[order], ids):
            raise ValueError('selected particle IDs differ from the trace')
        positions = np.column_stack([particles[f'x_{axis}'][rows][order] for axis in (1, 2, 3)])
        if not np.isfinite(positions).all() or np.any((positions < 0) | (positions >= 1)):
            raise ValueError('unusable parent coordinates')
    delta = positions - center
    delta -= np.rint(delta)
    return np.linalg.norm(delta, axis=1) * (box_h / (h0 / 100))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('trace_dir', type=Path)
    parser.add_argument('ic_dir', type=Path)
    parser.add_argument('row_map', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()

    summary_path = args.trace_dir / 'summary.json'
    trace_path = args.trace_dir / 'candidate_traces.npz'
    log_path = args.ic_dir / 'music.log'
    mask_path = args.ic_dir / 'ics/level_012/ic_refmap'
    inputs = {
        summary_path: '2a18cddb2040ba004532992bea11a21617d1113132483f7c4e187edbe08e623d',
        trace_path: '2a9ab84a73b4783618e4965bfd55d4e0ccae03a3732fe16a350452f0fa9a4116',
        log_path: '13417ffa39297a256b70be84f4b6cf6ca4362c9fe35e89d611cb262825b387e5',
        mask_path: 'df43b731d3b80b6eae6b2ae41f6f30d469e3d9b9fa3fc6358d2649adbf847227',
        args.row_map: '1b773e14c999490f22fba616c0edc98475469da8994d633a26b28526883c2525',
    }
    for path, expected in inputs.items():
        verify(path, expected)
    summary = json.loads(summary_path.read_text())
    candidate, = [row for row in summary['candidates'] if row['group_id'] == 434]
    with np.load(trace_path, allow_pickle=False) as trace:
        ids = trace['g434_r3_ids']
        cells = trace['g434_r3_cell_xyz'].astype(int)
        inner_ids = trace['g434_r2_ids']
    if not np.all(np.diff(ids) > 0) or len(np.unique(cells, axis=0)) != len(ids):
        raise ValueError('invalid IDs or Lagrangian cells')
    shifts = re.findall(r'Domain will be shifted by \(\s*(-?\d+),\s*(-?\d+),\s*(-?\d+)\)', log_path.read_text())
    shift, = [np.array(row, dtype=int) for row in shifts]
    registered = (cells + shift) % BASE_N
    snapshot = Path(summary['parent_snapshot'])
    if snapshot.name != 'data_00003.h5' or 'lcdm_z0_parent_direct_1271100' not in snapshot.parts:
        raise ValueError('wrong parent snapshot identity')
    dist_r200 = parent_distances(snapshot, args.row_map, ids, candidate['center_box']) / candidate['provisional_R200c_mpc']
    if not np.array_equal(ids[dist_r200 <= 2], inner_ids) or not np.all(dist_r200 <= 3):
        raise ValueError('sphere membership differs from the archived trace')

    mask, offset, mass = read_finest_mask(mask_path)
    counts = coverage(mask, offset, registered)
    buffer_offsets = np.array(list(product((-1, 0, 1), repeat=3)))
    spheres = {}
    for radius in (1, 2, 3):
        selection = dist_r200 <= radius
        padded = np.unique((registered[selection, None] + buffer_offsets).reshape(-1, 3) % BASE_N, axis=0)
        spheres[str(radius)] = {
            'trace': summarize(counts[selection]),
            'trace_and_one_parent_cell_buffer': summarize(coverage(mask, offset, padded)),
        }
    report = {
        'scope': 'Coverage by the stored finest GRAFIC mask before displacements or RAMSES initialization.',
        'parent_snapshot': str(snapshot),
        'verified_input_sha256': {str(path): digest for path, digest in inputs.items()},
        'MUSIC_shift_base_cells_xyz': shift.tolist(),
        'finest_origin_cells_xyz': offset.tolist(),
        'finest_cdm_particle_mass_msun_from_header': mass,
        'spheres_in_parent_R200c_units': spheres,
        'incomplete_cells': [
            {'parent_id': int(ids[i]), 'initial_cell_xyz': cells[i].tolist(),
             'parent_final_radius_over_R200c': float(dist_r200[i]), 'marked_finest_cells': int(counts[i])}
            for i in np.flatnonzero(counts < CHILDREN)
        ],
    }
    with args.output.open('x', encoding='utf-8') as stream:
        stream.write(json.dumps(report, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
