#!/usr/bin/env python3
"""Compare stored MUSIC noise at common refined coordinates in the Group 434 trace."""

import argparse
import hashlib
from itertools import product
import json
from pathlib import Path
import re
import struct

import numpy as np


BASE_LEVEL = 8
LEVELS = range(9, 13)
HEADER = struct.Struct('<3I')
TRACE_SHA256 = '2a9ab84a73b4783618e4965bfd55d4e0ccae03a3732fe16a350452f0fa9a4116'
GRID_ROW = re.compile(r'Level\s+(\d+)\s*: +offset = \(([^)]+)\)[^\n]*\n[^\n]*size = \(([^)]+)\)')


def integer_triplet(text):
    values = np.array(text.split(','), dtype=int)
    if values.shape != (3,):
        raise ValueError('invalid MUSIC geometry triplet')
    return values


def cache_geometry(run):
    log = (run / 'g434/music.conf_log.txt').read_text()
    if not re.search(r'rng-profile L=12 .* store=', log):
        raise ValueError(f'The final white-noise cache has not been stored in {run}')
    if 'COMPUTING DARK MATTER DISPLACEMENTS' not in (run / 'music.log').read_text():
        raise ValueError(f'MUSIC has not moved beyond noise construction in {run}')
    domain = log.split('Grid structure for density convolution:')[1].split('Computing white noise...')[0]
    match, = re.findall(r'Domain shifted by\s*\(([^)]+)\)', domain)
    shift = integer_triplet(match)
    absolute = np.zeros(3, dtype=int)
    grids = {}
    for level, offset, shape in GRID_ROW.findall(domain):
        level = int(level)
        absolute = 2 * (absolute + integer_triplet(offset))
        size = integer_triplet(shape)
        if level == BASE_LEVEL:
            if not np.all(absolute == 0) or not np.all(size == 2**BASE_LEVEL):
                raise ValueError(f'Unexpected base grid in {run}')
            continue
        # MUSIC stores twice the density-convolution rectangle, centered on the same region.
        dimensions = 2 * size
        origin = absolute - 2**(level - BASE_LEVEL) * shift - dimensions // 4
        grids[level] = (origin, tuple(dimensions))
    if sorted(grids) != list(LEVELS):
        raise ValueError(f'Unexpected refinement hierarchy in {run}')
    return grids


def sample_cache(run, level, geometry, nodes):
    origin, dimensions = geometry[level]
    path = run / f'g434/wnoise_{level:04d}.bin'
    before = path.stat()
    with path.open('rb') as stream:
        header = HEADER.unpack(stream.read(HEADER.size))
        if header != dimensions or before.st_size != HEADER.size + 8 * int(np.prod(dimensions)):
            raise ValueError(f'Wrong shape or size for {path}')
    local = (nodes - origin) % 2**level
    if np.any(local >= dimensions):
        raise ValueError(f'Trace sample lies outside {path}')
    data = np.memmap(path, dtype='<f8', mode='r', offset=HEADER.size, shape=dimensions)
    values = data[local[..., 0], local[..., 1], local[..., 2]]
    after = path.stat()
    if before.st_mtime_ns != after.st_mtime_ns or before.st_size != after.st_size or not np.isfinite(values).all():
        raise ValueError(f'Unstable or nonfinite sample in {path}')
    description = {
        'file': str(path),
        'cache_start_xyz_in_unshifted_level_cells': origin.tolist(),
        'cache_shape_xyz': list(map(int, dimensions)),
        'cache_bytes': before.st_size,
        'sampled_values_sha256': hashlib.sha256(values.astype('<f8', copy=False).tobytes()).hexdigest(),
    }
    return values, description


def statistics(old, new):
    difference = new - old
    old_centered = old - old.mean(axis=1, keepdims=True)
    difference_centered = difference - difference.mean(axis=1, keepdims=True)
    return {
        'reference_rms': float(np.sqrt(np.mean(old**2))),
        'difference_rms': float(np.sqrt(np.mean(difference**2))),
        'difference_rms_over_reference_rms': float(np.sqrt(np.mean(difference**2) / np.mean(old**2))),
        'difference_rms_over_reference_rms_after_local_mean_removal': float(
            np.sqrt(np.mean(difference_centered**2) / np.mean(old_centered**2))
        ),
        'pearson_correlation': float(np.corrcoef(old.ravel(), new.ravel())[0, 1]),
        'different_sign_count': int(np.count_nonzero(np.signbit(old) != np.signbit(new))),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('enclosing', type=Path)
    parser.add_argument('trace', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    with args.trace.open('rb') as handle:
        if hashlib.file_digest(handle, 'sha256').hexdigest() != TRACE_SHA256:
            raise ValueError('trace checksum differs from the Group 434 archive')
    with np.load(args.trace, allow_pickle=False) as arrays:
        cells = arrays['g434_r3_cell_xyz'].astype(int)
    geometries = [cache_geometry(run) for run in (args.reference, args.enclosing)]
    report = {
        'scope': 'Common-coordinate samples of stored random fields. The runs differ in geometry and thread count.',
        'trace_sha256': TRACE_SHA256,
        'parent_cells': len(cells),
        'levels': {},
    }
    for level in LEVELS:
        width = 2**(level - BASE_LEVEL)
        length = min(width, 4)
        start = (width - length) // 2
        subgrid = np.array(list(product(range(start, start + length), repeat=3)))
        nodes = cells[:, None] * width + subgrid
        old, old_source = sample_cache(args.reference, level, geometries[0], nodes)
        new, new_source = sample_cache(args.enclosing, level, geometries[1], nodes)
        report['levels'][str(level)] = {
            'sample_cube_side_cells_per_parent_cell': length,
            'sample_count': int(old.size),
            'reference_source': old_source,
            'enclosing_source': new_source,
            **statistics(old, new),
        }
    with args.output.open('x', encoding='utf-8') as output:
        output.write(json.dumps(report, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
