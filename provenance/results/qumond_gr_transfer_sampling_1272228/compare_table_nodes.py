#!/usr/bin/env python3
"""Separate CAMB output differences from interpolation on the parent mesh."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline


FIELDS = ('baryon_density', 'newtonian_baryon_velocity')
BAND_EDGES = (0.25, 0.5, 1, 2, 4, 8, 16, 32, 56, 100, 118)
TRANSFER_HASHES = (
    'd4f6f048a782ba3de46f19f57cc02449c9c9aef43ac6905fd5401f6bc48d663d',
    '5164770087306c4952b44305efd62d0b90cd4f76985c476eeec866dfd3ddc5b1',
)


def read_transfer(path, expected_hash, columns=(0, 2, 11)):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
        if digest.hexdigest() != expected_hash:
            raise ValueError(f'transfer digest mismatch: {path}')
        handle.seek(0)
        table = np.loadtxt(handle, usecols=columns)
    if not np.isfinite(table).all() or table[0, 0] <= 0 or np.any(np.diff(table[:, 0]) <= 0):
        raise ValueError(f'unusable transfer table: {path}')
    return table


def parent_modes():
    size, box = 256, 25.0
    axis_sq = np.rint(size * np.fft.fftfreq(size)).astype(np.int32) ** 2
    radius_sq = axis_sq[:, None, None] + axis_sq[None, :, None] + axis_sq[None, None, :]
    counts = np.bincount(radius_sq.ravel())
    modes = np.flatnonzero(counts[1:]) + 1
    return np.sqrt(modes) * (2 * np.pi / box), counts[modes]


def differences(candidate, reference, weights=None):
    scale = np.sqrt(np.average(reference**2, weights=weights, axis=0))
    rms = np.sqrt(np.average((candidate - reference)**2, weights=weights, axis=0)) / scale
    eligible = np.abs(reference) >= 0.01 * scale
    unequal = np.sign(candidate) != np.sign(reference)
    result = {}
    for i, field in enumerate(FIELDS):
        mask = eligible[:, i]
        field_weights = None if weights is None else weights[mask]
        result[field] = {
            'rms_difference_over_reference_rms': float(rms[i]),
            'sign_disagreement_fraction_excluding_reference_near_zero': float(
                np.average(unequal[mask, i], weights=field_weights)
            ),
        }
    return result


def analyze(coarse, fine):
    coarse_k, fine_k = coarse[:, 0], fine[:, 0]
    coarse_x, fine_x = np.log(coarse_k), np.log(fine_k)
    indices = np.minimum(np.searchsorted(fine_k, coarse_k), len(fine_k) - 1)
    matched = coarse_k == fine_k[indices]

    wave, weights = parent_modes()
    log_wave = np.log(wave)
    coarse_spline = CubicSpline(coarse_x, coarse[:, 1:], bc_type='natural', extrapolate=False)
    fine_spline = CubicSpline(fine_x, fine[:, 1:], bc_type='natural', extrapolate=False)
    coarse_field, fine_field = coarse_spline(log_wave), fine_spline(log_wave)
    fine_linear = np.column_stack([np.interp(log_wave, fine_x, fine[:, i]) for i in (1, 2)])

    # Reuse the fine solution on the coarse grid without another CAMB solve.
    overlap = (coarse_k >= fine_k[0]) & (coarse_k <= fine_k[-1])
    overlap_x = coarse_x[overlap]
    coarsened_fine = CubicSpline(overlap_x, fine_spline(overlap_x), bc_type='natural', extrapolate=False)(log_wave)
    if not all(np.isfinite(values).all() for values in (coarse_field, fine_field, coarsened_fine)):
        raise ValueError('table overlap must cover every nonzero parent mode')

    bands = []
    for lower, upper in zip(BAND_EDGES, BAND_EDGES[1:]):
        nodes = matched & (coarse_k >= lower) & (coarse_k < upper)
        band = (wave >= lower) & (wave < upper)
        result = {
            'k_range_h_Mpc': [lower, upper],
            'exact_shared_table_nodes': int(np.count_nonzero(nodes)),
            'parent_mode_count': int(weights[band].sum()),
            'native_coarse_vs_fine_at_exact_nodes': differences(coarse[nodes, 1:], fine[indices[nodes], 1:]),
        }
        if np.any(band):
            result['parent_modes'] = {
                name: differences(first[band], second[band], weights[band])
                for name, first, second in (
                    ('native_coarse_vs_fine_cubic', coarse_field, fine_field),
                    ('fine_linear_vs_cubic', fine_linear, fine_field),
                    ('coarsened_fine_vs_fine_cubic', coarsened_fine, fine_field),
                    ('native_coarse_vs_coarsened_fine_cubic', coarse_field, coarsened_fine),
                )
            }
        bands.append(result)
    return {
        'scope': 'Archived baryon-only GR CAMB output at z=49, with no extrapolation, ODE rerun or realized IC fields.',
        'columns': dict(zip(FIELDS, (3, 12))),
        'transfer_sha256': dict(zip(('51200', '102400'), TRANSFER_HASHES)),
        'total_table_rows': [len(coarse), len(fine)],
        'exact_shared_table_nodes_total': int(np.count_nonzero(matched)),
        'parent_mesh': {'side_cells': 256, 'box_h_inv_Mpc': 25.0, 'last_mode_h_Mpc': float(wave[-1])},
        'bands': bands,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('coarse', type=Path, help='dense_transfer.dat from Grammar job 1271319')
    parser.add_argument('fine', type=Path, help='dense_transfer.dat from Grammar job 1272226')
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    result = analyze(read_transfer(args.coarse, TRANSFER_HASHES[0]), read_transfer(args.fine, TRANSFER_HASHES[1]))
    with args.output.open('x', encoding='utf-8') as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write('\n')


if __name__ == '__main__':
    main()
