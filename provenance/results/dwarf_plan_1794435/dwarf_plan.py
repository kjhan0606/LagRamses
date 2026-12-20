"""Forecast IC storage and radial sampling without selecting by kinematics."""
import csv
import json
import math
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path.cwd()))
from dwarf_aperture import APERTURES

BOX = 25000/.6736  # physical kpc at z=0
GIB = 2**30


def read(name):
    with open(name) as stream:
        return list(csv.DictReader(stream))


def coverage():
    profiles = {}
    for galaxy,(angles,distance) in APERTURES.items():
        rings = angles*distance*np.deg2rad(1/3600)
        dr = np.diff(rings).min()
        levels = {count:math.ceil(math.log2(BOX*count/dr)) for count in (1,2,4,8)}
        for count,level in levels.items():
            assert count <= dr*2**level/BOX < 2*count
        profiles[galaxy] = dict(radii_kpc=rings.tolist(), min_gap_kpc=dr,
            level_by_cells_per_min_gap=levels,
            cells_per_gap_at_level={l:dr*2**l/BOX for l in (12,13,16,17,18,19,20,21)})
    for row in read('aperture/intervals.csv'):
        angles = APERTURES[row['galaxy']][0]
        i, = np.flatnonzero(angles==float(row['lo_arcsec']))
        assert angles[i+1]==float(row['hi_arcsec'])
        np.testing.assert_allclose(profiles[row['galaxy']]['radii_kpc'][i:i+2],
            [float(row[key]) for key in ('lo_kpc','hi_kpc')],rtol=0,atol=1e-12)
    return profiles


def main(n):
    profiles = coverage()
    regions = json.loads(Path('regions/regions.json').read_text())
    screen = read('screen.csv')
    forecasts = {}
    for row in screen:
        if row['status']!='forecast':
            continue
        key = row['group_id']
        region = regions[key]
        last = int(row['level'])
        grids = region['levels']
        assert [g['level'] for g in grids]==list(range(8,last+1))
        assert last in (12,13) and float(row['min_equiv'])>=1.e6
        old = sum(12+8*g['noise_side']**3 for g in grids)
        periodic = 12+8*512**3+sum(12+8*g['noise_side']**3 for g in grids[2:])
        fields = sum(12*(56+8*g['size'][2]+4*math.prod(g['size'])) for g in grids)
        assert math.isclose(old/GIB,float(row['cache_GiB']))
        assert math.isclose(fields/GIB,float(row['grafic_GiB']))
        if n==256 and key=='973':
            assert periodic==sum((Path('cache')/f'wnoise_{l:04}.bin').stat().st_size for l in range(9,13))
        forecasts[key] = dict(ranks=json.loads(row['ranks']), cross_resolution=row['cross_resolution'],
            all_above_500=row['all_above_500']=='True', level=last,min_equiv=float(row['min_equiv']),
            periodic_noise_GiB=periodic/GIB, grafic_GiB=fields/GIB,
            total_GiB=(periodic+fields)/GIB, diagonal_k_h_mpc=math.sqrt(3)*math.pi*2**last/25,
            dx_initial_comoving_kpc=BOX/2**last)
    assert set(forecasts)==set(regions)
    if n==256:
        assert set(forecasts)=={'973','1059'}
    Path('plan.json').write_text(json.dumps(dict(parent=n,screened=len(screen),forecasts=forecasts,
        apertures=profiles,scope='No reranking. Geometric sampling at z=0 only. Check evolved force convergence independently.'),
        indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main(int(sys.argv[1]))
