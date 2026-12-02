#!/usr/bin/env python3
"""Reproduce the archived mask and enclose complete Group 434 trace cells."""

import argparse
from itertools import product
import json
from pathlib import Path
import re

import numpy as np

from audit_trace_coverage import BASE_N, CHILD_WIDTH, FINE_N, coverage, read_finest_mask, verify


def read_ellipsoid(log):
    text = log.read_text()
    center = re.search(r'xc = \( ([^\n)]+) \)', text)
    matrix = re.search(r'Ellipsoid matrix determined as\n\s*\( ([^\n)]+) \)\n\s*A = \( ([^\n)]+) \)\n\s*\( ([^\n)]+) \)', text)
    if center is None or matrix is None:
        raise ValueError('MUSIC ellipsoid coefficients are missing')
    c = np.fromstring(center[1], sep=' ')
    a = np.array([np.fromstring(row, sep=' ') for row in matrix.groups()])
    if c.shape != (3,) or a.shape != (3, 3) or not np.array_equal(a, a.T):
        raise ValueError('unexpected MUSiC ellipsoid shape')
    return c, a


def ellipsoid_radius_squared(points, center, matrix):
    delta = points - center
    delta -= np.rint(delta)
    return np.einsum('...i,ij,...j->...', delta, matrix, delta)


def count_oct_mask(center, matrix):
    extent = np.sqrt(np.diag(np.linalg.inv(matrix)))
    axes = [
        np.arange(2 * int(np.floor((c - e) * FINE_N / 2)), 2 * int(np.ceil((c + e) * FINE_N / 2)) + 2, 2)
        for c, e in zip(center, extent)
    ]
    xx, yy = np.meshgrid(*axes[:2])
    count = 0
    for z in axes[2]:
        sample_points = (np.stack((xx, yy, np.full_like(xx, z)), axis=-1) + 0.5) / FINE_N
        count += int(np.count_nonzero(ellipsoid_radius_squared(sample_points, center, matrix) <= 1))
    return count * 8


def design(center, matrix, cells, actual_counts):
    eigenvalues, directions = np.linalg.eigh(matrix)
    if np.any(eigenvalues <= 0):
        raise ValueError('the ellipsoid matrix must be positive definite')
    axes = 1 / np.sqrt(eigenvalues)

    def with_plugin_expansion(scale):
        expanded_axes = scale * axes + 1 / FINE_N
        return (directions / expanded_axes**2) @ directions.T

    baseline = with_plugin_expansion(1.0)
    # MUSiC evaluates the first cell center in each oct, then marks all eight.
    oct_sample = np.array(list(product(range(0, CHILD_WIDTH, 2), repeat=3))) + 0.5
    points = (CHILD_WIDTH * cells[:, None, :] + oct_sample) / FINE_N
    reproduced = np.count_nonzero(ellipsoid_radius_squared(points, center, baseline) <= 1, axis=1) * 8
    if not np.array_equal(reproduced, actual_counts):
        raise ValueError('the reconstructed ellipsoid does not reproduce the trace mask')

    vertices = np.array(list(product((0, 1), repeat=3)))
    options = {}
    for label, target in (
        ('entire_trace', cells),
        ('trace_and_one_parent_cell_buffer', np.unique(
            (cells[:, None] + np.array(list(product((-1, 0, 1), repeat=3)))).reshape(-1, 3) % BASE_N, axis=0
        )),
    ):
        corners = (target[:, None, :] + vertices) / BASE_N
        scale = float(np.sqrt(ellipsoid_radius_squared(corners, center, matrix).max()))
        expanded = with_plugin_expansion(scale)
        max_radius_squared = float(ellipsoid_radius_squared(corners, center, expanded).max())
        if max_radius_squared >= 1:
            raise ValueError('the enlarged ellipsoid leaves corners uncovered')
        options[label] = {
            'parent_cells': len(target),
            'unpadded_axis_scale': scale,
            'music_input_matrix': (matrix / scale**2).tolist(),
            'largest_vertex_radius_squared_after_expansion': max_radius_squared,
            'analytic_level12_marked_cells_after_expansion': count_oct_mask(center, expanded),
        }
    return {
        'center_in_unshifted_box': center.tolist(),
        'archived_unpadded_matrix': matrix.tolist(),
        'archived_unpadded_axes_in_box_units': axes.tolist(),
        'trace_cells_reproduced': len(cells),
        'analytic_archived_level12_marked_cells': count_oct_mask(center, baseline),
        'scope': 'Analytic oct geometry from printed MUSiC coefficients and the archived mask. No regenerated initial fields.',
        'options': options,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('trace_npz', type=Path)
    parser.add_argument('ic_directory', type=Path)
    parser.add_argument('output_json', type=Path)
    parser.add_argument('output_music_setup', type=Path)
    args = parser.parse_args()

    root = Path(__file__).resolve().parent
    inventory = json.loads((root / 'trace_coverage.json').read_text())
    hashes = {Path(path).name: digest for path, digest in inventory['verified_input_sha256'].items()}
    log, mask_path = args.ic_directory / 'music.log', args.ic_directory / 'ics/level_012/ic_refmap'
    for source in (args.trace_npz, log, mask_path):
        verify(source, hashes[source.name])
    with np.load(args.trace_npz, allow_pickle=False) as trace:
        cells = trace['g434_r3_cell_xyz'].astype(int)
    mask, offset, _ = read_finest_mask(mask_path)
    registered = (cells + inventory['MUSIC_shift_base_cells_xyz']) % BASE_N
    result = design(*read_ellipsoid(log), cells, coverage(mask, offset, registered))
    raw = json.loads((root / 'geometry_audit.json').read_text())
    result['archived_level12_marked_cells'] = raw['levels']['12']['fields']['ic_refmap']['one_count']
    with args.output_json.open('x', encoding='utf-8') as output:
        output.write(json.dumps(result, indent=2, allow_nan=False) + '\n')

    def coordinates(values):
        return ', '.join(f'{value:.12g}' for value in values)

    matrix = result['options']['entire_trace']['music_input_matrix']
    with args.output_music_setup.open('x', encoding='utf-8') as output:
        output.write('# Geometry diagnostic. Replace region_point_file with the explicit ellipsoid.\n[setup]\n')
        output.write('region = ellipsoid\n')
        output.write(f"region_ellipsoid_center = {coordinates(result['center_in_unshifted_box'])}\n")
        for i, row in enumerate(matrix):
            output.write(f'region_ellipsoid_matrix[{i}] = {coordinates(row)}\n')


if __name__ == '__main__':
    main()
