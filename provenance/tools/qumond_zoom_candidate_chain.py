"""Summarize Eulerian peak registration across three QUMOND parent epochs.

The registered neighbours are geometric peak matches, not Lagrangian tracing.
"""
import argparse
import json
import math
from pathlib import Path


def periodic_distance(a, b, n):
    if len(a) != 3 or len(b) != 3 or n <= 0:
        raise ValueError('Expected three coordinates and a positive periodic grid')
    if any(not isinstance(x, int) or not 0 <= x < n for x in [*a, *b]):
        raise ValueError('Coordinate outside the periodic grid')
    d = [min((x-y) % n, (y-x) % n) for x, y in zip(a, b)]
    return math.sqrt(sum(v*v for v in d))


def summarize(prior, tag, mask, later):
    n = prior['grid']
    reg = later['peak_registration']
    if reg['grid'] != n or not 0.045 <= later['aexp'] < 0.046:
        raise ValueError('Unexpected parent grid or late epoch')
    if not math.isclose(1/(1+reg['initial_redshift']), tag['aexp'], rel_tol=1e-9):
        raise ValueError('Later registration does not begin at the tagged z49 epoch')
    old = next(row for row in prior['candidates'] if row['sigma'] == 1 and row['final_rank'] == 1)
    if old['nearest_initial_peak'] != mask['initial_center_xyz'] or old['final_cell'] != mask['registered_z49_peak']:
        raise ValueError('The earlier geometric registration and tag refer to different peaks')
    aperture = next(row for row in tag['candidate_apertures']
                    if row['center_xyz'] == old['final_cell'] and row['radius_parent_cells'] == 2)
    rows = []
    for row in reg['candidates']:
        if row['sigma'] != 1:
            continue
        dist = periodic_distance(row['nearest_initial_peak'], old['final_cell'], n)
        rows.append(dict(late_rank=row['final_rank'], late_cell=row['final_cell'],
                         late_density_contrast=row['final_smoothed_contrast'],
                         nearest_z49_peak=row['nearest_initial_peak'],
                         nearest_z49_rank=row['nearest_initial_rank'],
                         distance_from_previously_selected_z49_peak_cells=dist,
                         nearest_z49_peak_is_previously_selected=dist == 0.,
                         late_to_nearest_z49_peak_cells=row['separation_cells']))
    if not rows or rows[0]['late_rank'] != 1:
        raise ValueError('No ordered late primary candidate')
    return dict(grid=n, initial_z99_peak=mask['initial_center_xyz'],
                selected_z49_peak=old['final_cell'],
                z49_aexp=tag['aexp'], late_aexp=later['aexp'],
                z49_tagged_fraction_in_two_cell_aperture=aperture['tagged_mass_fraction'],
                z49_global_invalid_tag_fraction_mass=tag['global_invalid_fraction_mass'],
                late_candidates=rows,
                interpretation=('Nearest periodic density peaks are Eulerian geometric matches. '
                    'The passive tag was measured only at z49. No late-time tagged '
                    'mass fraction, complete Lagrangian catchment, collapsed galaxy, '
                    'zoom contamination, or force convergence is established.'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('prior', 'tag', 'mask', 'later', 'output'):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    result = summarize(*(json.loads(getattr(args, key).read_text()) for key in ('prior','tag','mask','later')))
    with args.output.open('x') as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write('\n')
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
