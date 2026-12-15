"""Predict the GRAFIC rectangles and cubic convolution sizes in lagMUSIC 4b81ae9."""
from configparser import ConfigParser
import json
from pathlib import Path
import re
import sys

import numpy as np

from dwarf_enclosure import enclose, covered
from rar_dwarf_rank import read, write


def hierarchy(center, matrix, last):
    """Ellipsoid, grafic2, padding=8, overlap=4, levelmin=8, align_top=no."""
    # region_ellipsoid.cc expands each principal radius by a cell and
    # extends the projected bounds for GRAFIC. The plugin stores floats.
    n = 2**last
    center = np.float32(center).astype(float)
    ev, vec = np.linalg.eigh(np.float32(matrix).astype(float))
    assert np.all(ev > 0)
    extent = np.sqrt((vec**2) @ ((n/np.sqrt(ev) + 1)**2)) + 9 + np.sqrt(3)
    shift = np.trunc((.5-center)*256).astype(int)
    center = center*n + shift*(n//256)
    left, right = np.floor([center-extent, center+extent]).astype(int)
    levels = []
    for level in range(last, 8, -1):
        left -= left % 2
        right += right % 2
        size = right-left
        # main.cc modify_grid_for_TF uses a cubic side divisible by four.
        side = int(max(size)) + 8
        side += side % 4
        if np.any(left < 0) or np.any(right > 2**level) or side > 2**level:
            raise ValueError('outside_domain')
        levels.append(dict(level=level, origin=left.tolist(), size=size.tolist(),
                           noise_side=2*side))
        left, right = left//2-8, right//2+8
    levels.append(dict(level=8, origin=[0]*3, size=[256]*3, noise_side=256))
    return shift.tolist(), levels[::-1]


def check_grids(region, log, last):
    config = ConfigParser()
    config.read(region)
    def xyz(key):
        return np.fromstring(config['setup'][key], sep=',')
    c = xyz('region_ellipsoid_center')
    a = [xyz(f'region_ellipsoid_matrix[{i}]') for i in range(3)]
    shift, levels = hierarchy(c, a, last)
    text = log.read_text()
    actual, = re.findall(r'Domain shifted by\s*\(([^)]+)\)', text)
    np.testing.assert_array_equal(shift, np.fromstring(actual, sep=',', dtype=int))
    sizes = [np.fromstring(t, sep=',', dtype=int) for t in re.findall(r'size = \(([^)]+)\)', text)]
    assert len(sizes) == len(levels)
    for i, (l, size) in enumerate(zip(levels, sizes, strict=True)):
        np.testing.assert_array_equal((2 if i else 1)*size, [l['noise_side']]*3)
    print('Verified G1059 shift and logged convolution sizes', last, [l['noise_side'] for l in levels])


def geometry(cells, n, last):
    assert len(cells) == len(np.unique(cells, axis=0))
    assert np.all((cells >= 0) & (cells < n))
    cells = cells.astype(np.int64)
    anchor = cells[0]
    unwrapped = (cells-anchor+n//2)%n - n//2 + anchor
    if max(np.ptp(unwrapped, axis=0)) >= n//2:
        raise ValueError('extended_trace')
    c, m = enclose(unwrapped, 4, n, last)
    if max(np.sqrt(np.diag(np.linalg.inv(m)))) >= .5:
        raise ValueError('extended_ellipsoid')
    assert covered(cells, 4, c, m, n, last).all()
    shift, grids = hierarchy(c, m, last)
    def line(key, values):
        return key+' = '+', '.join(format(v, '.16g') for v in values)+'\n'
    config = '[setup]\nregion = ellipsoid\n'+line('region_ellipsoid_center', c)
    config += ''.join(line(f'region_ellipsoid_matrix[{i}]', m[i]) for i in range(3))
    return config, shift, grids


def main(n, source, out):
    ref = Path(__file__).resolve().parents[1]/'results'
    for last, pad, job in [(11,8,'l11_1756821'), (12,4,'ic_1756774')]:
        check_grids(ref/f'ddo47_buffer_1756732/products/region_4_{pad}.ini',
                    ref/f'g1059_phase_1756836/products/lcdm_g1059_{job}.txt', last)
    assert n in (256, 512)
    groups = read(source/'groups.csv')
    centers = {r['group_id']: r['centers'] for r in json.loads((source/'centers.json').read_text())}
    assert len(centers) == len(groups)
    rows, configs = [], {}
    with np.load(source/'traces.npz') as trace:
        for r in groups:
            g = int(r['group_id'])
            row = {k:r[k] for k in ('group_id','lists','passes','all_above_500','n12','n13')}
            rows.append(row)
            if r['passes'] != 'True':
                row['status'] = 'failed_center_or_neighbor'
                continue
            cells = trace[f'g{g}_r4_cell_xyz']
            assert len(cells) == int(r['count_r4'])
            assert len(centers[g]) == 5 and all(t['crossing_bracketed'] for t in centers[g])
            minimum = min(t['n200c_equiv'] for t in centers[g])
            last = 12 if minimum * (4096//n)**3 >= 1.e6 else 13
            row.update(level=last, min_equiv=minimum*(2**last//n)**3, blocks=len(cells))
            assert row['min_equiv'] >= 1.e6
            try:
                config, shift, levels = geometry(cells, n, last)
            except ValueError as exc:
                if str(exc) not in ('extended_trace','extended_ellipsoid','outside_domain'):
                    raise
                row['status'] = str(exc)
                continue
            if n == 256 and g == 1059:
                assert levels[-1]['noise_side'] == 3192 and shift == [-43,126,-127]
            side = levels[-1]['noise_side']
            noise = sum(12 + 8*l['noise_side']**3 for l in levels)
            # Twelve binary32 grids per level with plane markers and headers.
            grafic = sum(12*(56+8*l['size'][2]+4*int(np.prod(l['size']))) for l in levels)
            row.update(status='forecast', noise_side=side, finest_GiB=8*side**3/2**30,
                       cache_GiB=noise/2**30, grafic_GiB=grafic/2**30)
            configs[g] = dict(setup=config, shift=shift, levels=levels)
            if n == 256:
                # A split parent cell and its complete octet have identical corners.
                octets = (cells.astype(int)[:,None]*2+np.indices((2,2,2)).reshape(3,-1).T).reshape(-1,3)
                from dwarf_enclosure import corners
                p = corners(cells.astype(int), 4, 256, last).reshape(-1,8,3)
                q = corners(octets, 4, 512, last).reshape(-1,8,8,3)
                np.testing.assert_array_equal(p, q[:,np.arange(8),np.arange(8)])
                print(g, 'octet outer corners verified', len(octets), 'grid', levels[-1])
    keys = list(dict.fromkeys(k for row in rows for k in row))
    write(out/'sizing.csv', rows, keys)
    (out/'regions.json').write_text(json.dumps(configs, allow_nan=False, indent=2)+'\n')
    print('Parent N, groups, passing, regions', n, len(rows),
          sum(r['passes']=='True' for r in rows), len(configs))


if __name__ == '__main__':
    main(int(sys.argv[1]), *map(Path, sys.argv[2:]))
