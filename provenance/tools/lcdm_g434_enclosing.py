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


def verify(root, reference):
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
    raw_noise, registered_noise = noise_digests(root / 'g434/wnoise_0008.bin', shift)
    reference_data = json.loads(reference.read_text())
    expected = reference_data['cases']['group434_lcdm_zoom']['registered_sha256']
    full_coverage = bool(np.all(counts == CHILDREN))
    same_noise = registered_noise == expected
    report = {
        'scope': 'Lagrangian mask geometry and level-8 phases before RAMSES initialization.',
        'domain_shift_xyz_base_cells': shift,
        'level_12_trace_coverage': summarize(counts),
        'all_trace_cells_fully_marked': full_coverage,
        'level_8_white_noise_sha256': raw_noise,
        'registered_level_8_white_noise_sha256': registered_noise,
        'reference_registered_level_8_white_noise_sha256': expected,
        'registered_parent_noise_matches': same_noise,
    }
    with (root / 'enclosing_audit.json').open('x', encoding='utf-8') as handle:
        handle.write(json.dumps(report, indent=2, allow_nan=False) + '\n')
    return full_coverage and same_noise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    prepare_parser = commands.add_parser('prepare')
    for name in ('original', 'fragment', 'output'):
        prepare_parser.add_argument(name, type=Path)
    verify_parser = commands.add_parser('verify')
    verify_parser.add_argument('root', type=Path)
    verify_parser.add_argument('reference', type=Path)
    args = parser.parse_args()
    if args.command == 'prepare':
        prepare(args.original, args.fragment, args.output)
    elif not verify(args.root, args.reference):
        raise SystemExit('enclosing mask or registered parent white noise failed verification')


if __name__ == '__main__':
    main()
