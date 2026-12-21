#!/usr/bin/env python3
"""Prepare and verify the enclosing Group 434 MUSIC initial conditions."""

import argparse
from configparser import ConfigParser
from hashlib import sha256
import json
import mmap
from pathlib import Path

import numpy as np

from audit_trace_coverage import BASE_N, CHILDREN, coverage, read_finest_mask, summarize
from verify_parent_noise import COORDINATES, GRID_SIZE, HEADER, registered_hash


REGION_KEYS = {'region', 'region_ellipsoid_center', *(f'region_ellipsoid_matrix[{i}]' for i in range(3))}


def read_config(path):
    conf = ConfigParser(interpolation=None)
    conf.optionxform = str
    with path.open(encoding='utf-8') as stream:
        conf.read_file(stream)
    return conf


def prepare(original, fragment, output):
    config = read_config(original)
    enclosure = read_config(fragment)['setup']
    if set(enclosure) != REGION_KEYS or enclosure['region'] != 'ellipsoid':
        raise ValueError('unexpected enclosing setup keys')
    if config['setup']['region'] != 'ellipsoid' or config['setup']['region_point_file'] != 'points.txt':
        raise ValueError('unexpected point-based MUSIC configuration')
    if config['output']['filename'] != 'ics':
        raise ValueError('unexpected baseline IC output path')
    config['setup'].pop('region_point_file')
    config['setup'].pop('region_point_level')
    config['setup'].update(enclosure)
    config['output']['filename'] = '../ics'
    with output.open('x', encoding='utf-8') as handle:
        config.write(handle)


def noise_digests(path, shift):
    with path.open('rb') as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as data:
        if len(data) != HEADER.size + 8 * GRID_SIZE**3 or HEADER.unpack_from(data) != (GRID_SIZE,) * 3:
            raise ValueError('unexpected base-grid white-noise file')
        return sha256(data).hexdigest(), registered_hash(data, shift, GRID_SIZE)


def open_base_noise(path, precision):
    dtype = np.dtype({"single": "<f4", "double": "<f8"}[precision])
    shape = (GRID_SIZE,) * 3
    with Path(path).open("rb") as stream:
        if stream.read(HEADER.size) != HEADER.pack(*shape):
            raise ValueError(f"unexpected base noise header in {path}")
        if stream.seek(0, 2) != HEADER.size + GRID_SIZE**3 * dtype.itemsize:
            raise ValueError(f"unexpected {precision}-precision base noise length in {path}")
        return np.memmap(stream, dtype=dtype, mode="r", offset=HEADER.size, shape=shape)


def compare_noise(path, shift, reference_path, reference_shift, candidate_precision="double"):
    first = open_base_noise(path, candidate_precision)
    second = open_base_noise(reference_path, "double")
    dx, dy, dz = np.asarray(shift) - reference_shift
    sum_squared, reference_sum_squared, max_abs, exact_count = 0.0, 0.0, 0.0, 0
    for x in range(GRID_SIZE):
        candidate = np.roll(first[(x + dx) % GRID_SIZE], (-dy, -dz), axis=(0, 1))
        anchor = second[x]
        if not np.isfinite(candidate).all() or not np.isfinite(anchor).all():
            raise ValueError('nonfinite level-8 white noise')
        diff = candidate - anchor
        sum_squared += float(np.sum(diff**2))
        reference_sum_squared += float(np.sum(anchor**2))
        max_abs = max(max_abs, float(np.max(np.abs(diff))))
        exact_count += int(np.count_nonzero(diff == 0))
    count = GRID_SIZE**3
    reference_rms = (reference_sum_squared / count)**0.5
    tolerance = 8 * float(np.finfo(first.dtype).eps) * reference_rms
    return {
        'candidate_precision': candidate_precision,
        'relative_rms_difference': (sum_squared / reference_sum_squared)**0.5 if reference_sum_squared else None,
        'exactly_equal_samples': exact_count,
        'total_samples': count,
        'rms_difference': (sum_squared / count)**0.5,
        'max_absolute_difference': max_abs,
        'reference_rms': reference_rms,
        'max_absolute_difference_limit': tolerance,
        'agrees_to_roundoff': bool(reference_rms > 0 and max_abs <= tolerance),
    }


def audit_parent_noise(run, reference, archive, shift):
    candidate = run / 'g434/wnoise_0008.bin'
    raw, registered = noise_digests(candidate, shift)
    anchor = json.loads(reference.read_text())['cases']['group434_lcdm_zoom']
    reference_path = archive / anchor['file']
    reference_shift = anchor['domain_shift_xyz_cells']
    reference_raw, reference_registered = noise_digests(reference_path, reference_shift)
    if (reference_raw != anchor['raw_sha256'] or reference_registered != anchor['registered_sha256']):
        raise ValueError('the archived Group 434 phase reference failed its checksums')
    return {
        'level_8_white_noise_sha256': raw,
        'registered_level_8_white_noise_sha256': registered,
        'reference_registered_level_8_white_noise_sha256': reference_registered,
        'registered_parent_noise_bitwise_equal': registered == reference_registered,
        'registered_noise_comparison': compare_noise(candidate, shift, reference_path, reference_shift),
    }


def verify(root, reference, archive, output):
    points = np.loadtxt(root / 'g434/points.txt')
    if points.shape != (2196, 3) or not np.isfinite(points).all() or np.any((points < 0) | (points >= 1)):
        raise ValueError('invalid Group 434 trace points')
    cells = np.floor(points * BASE_N).astype(int)
    if len(np.unique(cells, axis=0)) != len(cells):
        raise ValueError('duplicate traced parent cells')
    matches = COORDINATES.findall((root / 'music.log').read_text())
    if len(matches) != 1:
        raise ValueError('expected a single MUSIC domain shift')
    shift = tuple(map(int, matches[0]))
    mask, offset, _ = read_finest_mask(root / 'ics/level_012/ic_refmap')
    counts = coverage(mask, offset, (cells + shift) % BASE_N)
    full_coverage = bool(np.all(counts == CHILDREN))
    noise = audit_parent_noise(root, reference, archive, shift)
    report = {
        'scope': 'Lagrangian mask geometry and level-8 phases before RAMSES initialization.',
        'domain_shift_xyz_base_cells': shift,
        'level_12_trace_coverage': summarize(counts),
        'all_trace_cells_fully_marked': full_coverage,
        **noise,
    }
    with output.open('x', encoding='utf-8') as handle:
        handle.write(json.dumps(report, indent=2, allow_nan=False) + '\n')
    return full_coverage and noise['registered_noise_comparison']['agrees_to_roundoff']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    prepare_parser = commands.add_parser('prepare')
    for name in ('original', 'fragment', 'output'):
        prepare_parser.add_argument(name, type=Path)
    verify_parser = commands.add_parser('verify')
    verify_parser.add_argument('root', type=Path)
    verify_parser.add_argument('reference', type=Path)
    verify_parser.add_argument('archive', type=Path, help='initial_conditions directory containing the archived phase reference')
    verify_parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.command == 'prepare':
        prepare(args.original, args.fragment, args.output)
    elif not verify(args.root, args.reference, args.archive, args.output):
        raise SystemExit('enclosing mask or registered parent white noise failed verification')


if __name__ == '__main__':
    main()
