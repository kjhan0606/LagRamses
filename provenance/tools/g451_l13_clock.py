"""Measure the clock of the saved Lambda CDM force in a verified G451 gas frame."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

from g451_force_clock_check import collect, rings, verify
from g451_force_points import plan


def read(path):
    return json.loads(Path(path).read_text())


def prepare(snapshot, report, ranks):
    snapshot = Path(snapshot).resolve()
    branch = read(report)['models']['l']
    if branch['checkpoint'] != str(snapshot):
        raise ValueError('The gas report refers to a different Lambda CDM snapshot')
    streaming = branch['gas_streaming']
    if streaming['status'] != 'measured':
        return dict(status=streaming['status'], reason=streaming['reason'])
    summary = read(snapshot.parents[1] / 'summary.json')
    frames = {'tag': streaming['profiles'][streaming['selections']['tag']]}
    plan(snapshot, frames, native=summary, ranks=ranks)
    return dict(status='prepared', rank_count=ranks, step=summary['step'], aexp=summary['aexp'])


def compare(root, ranks):
    root = Path(root)
    meta = read(root / 'geometry.json')
    before, after, dt, _ = collect(root, meta, ranks)
    checks = verify(np.load(root / 'checkpoint_sample.npy', allow_pickle=False), before, after, dt)
    measured = list(rings(meta, before, after))
    with open(root / 'rings.csv', 'x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(measured[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(measured)
    resolved = [row for row in measured if row['delta_g_dex'] is not None
                and row['central_hits'] == 0 and row['proper_kpc'] >= 2 * row['cell_kpc']]
    return dict(step=meta['step'], aexp=meta['a'], redshift=1 / meta['a'] - 1, checks=checks,
                resolved_proper_kpc=[row['proper_kpc'] for row in resolved],
                max_abs_force_offset_dex=max((abs(row['delta_g_dex']) for row in resolved), default=None),
                max_abs_equivalent_speed_offset_kms=max((abs(row['refreshed_vc_kms'] - row['saved_vc_kms'])
                                                         for row in resolved), default=None),
                max_abs_streaming_speed_offset_kms=max((abs(row['delta_vphi_kms'])
                                                        for row in resolved), default=None),
                scope='Instantaneous accelerations and gas velocities at the tagged gas peak.')


if __name__ == '__main__':
    mode, *args = sys.argv[1:]
    if mode == 'prepare':
        snapshot, report, ranks = args
        result = prepare(snapshot, report, int(ranks))
    elif mode == 'compare':
        root, ranks = args
        result = compare(root, int(ranks))
    else:
        raise ValueError(f'Unknown mode {mode}')
    print(json.dumps(result, indent=2, allow_nan=False, default=lambda value: value.item()))
