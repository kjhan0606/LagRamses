"""Generate a z=99 two-fluid pilot for Group 973 and verify its realized GRAFIC fields."""
from contextlib import redirect_stdout
from itertools import product
import json
from pathlib import Path
import re
import sys

import numpy as np

from g1059_ic import prepare, verify
from lcdm_g434_convergence import run as signed_modes
from lcdm_g434_trace_density import grid
from rar_dwarf_rank import read


def noise(path, side):
    path = Path(path)
    np.testing.assert_array_equal(np.fromfile(path, dtype='<u4', count=3), [side]*3)
    assert path.stat().st_size == 12+8*side**3
    return np.memmap(path, mode='r', dtype='<f8', offset=12, shape=(side,)*3)


def level9(cells, forecast, reference, work='g973'):
    text = (Path(work)/'music.conf_log.txt').read_text().split('Grid structure for density convolution:',1)[1]
    offset, size = re.search(r'Level\s+9 :\s+offset = \(([^)]+)\).*?size = \(([^)]+)\)', text, re.S).groups()
    offset = np.fromstring(offset, sep=',', dtype=int)
    side = forecast['levels'][1]['noise_side']
    np.testing.assert_array_equal(2*np.fromstring(size, sep=',', dtype=int), [side]*3)
    origin = 2*offset-2*np.array(forecast['shift'])-side//4
    fine = (2*cells[:,None]+np.array(list(product((0,1),repeat=3)))).reshape(-1,3)
    idx = (fine-origin)%512
    assert np.all(idx < side)
    values = noise(Path(work)/'wnoise_0009.bin', side)[tuple(idx.T)]
    parent = noise(reference, 512)
    ref = parent[tuple(fine.T)]
    control = parent[tuple(((fine+[1,0,0])%512).T)]
    return dict(samples=len(values), correlation=float(np.corrcoef(values,ref)[0,1]),
                displaced_x=float(np.corrcoef(values,control)[0,1]),
                relative_rms=float(np.linalg.norm(values-ref)/np.linalg.norm(ref)))


def main(args):
    forecast = json.loads(Path('regions.json').read_text())['973']
    row, = [r for r in read(Path('sizing.csv')) if int(r['group_id']) == 973]
    assert row['passes']=='True' and row['all_above_500']=='False'
    assert row['status']=='forecast' and int(row['level'])==12 and float(row['min_equiv'])>1.e6
    assert float(row['finest_GiB'])<4 and float(row['cache_GiB'])+float(row['grafic_GiB'])<8
    with np.load('traces.npz') as data:
        cells = data['g973_r4_cell_xyz'].astype(int)
        assert cells.shape == (989,3) and np.all((0<=cells)&(cells<256))
        assert len(np.unique(cells, axis=0))==989
        assert np.isin(data['g973_r3_ids'], data['g973_r4_ids']).all()
    if args == ['prepare']:
        Path('region.ini').write_text(forecast['setup'])
        np.savetxt('points.txt', (cells+.5)/256, fmt='%.12f')
        prepare(12, work='g973')
        return
    base8, base9 = map(Path, args)
    verify(base8, 12, work='g973', count=989)
    report = json.loads(Path('audit.json').read_text())
    assert report['shift_xyz'] == forecast['shift']
    rows = []
    for layer in forecast['levels']:
        level = layer['level']
        noise(Path(f'g973/wnoise_{level:04d}.bin'), layer['noise_side'])
        directory = Path(f'ics/level_{level:03d}')
        field, origin = grid(directory/'ic_deltab',99,level)
        mask = grid(directory/'ic_refmap',99,level)[0]
        np.testing.assert_array_equal(mask, grid(directory/'ic_pvar_00001',99,level)[0])
        np.testing.assert_array_equal(origin, layer['origin'])
        assert list(field.shape[::-1]) == layer['size']
        rows.append(dict(level=level, dimensions=layer['size'], marked=int(mask.sum(dtype=np.int64)),
                         minimum=float(field.min()), below_tenth=int(np.count_nonzero(field < -.9)),
                         nonpositive=int(np.count_nonzero(field <= -1))))
    with open('density_velocity.json','x') as stream, redirect_stdout(stream):
        signed_modes(Path('.'), work='g973')
    result = dict(group=973, z=99, levels=rows, noise9=level9(cells,forecast,base9),
                  n_equiv_min=float(row['min_equiv']), particle_count_measured=False,
                  scope='DDO 47 high M/L IC diagnostic only. No evolution.')
    Path('gas_and_phase.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    assert report['traced_nonpositive']==0
    assert not any(r['below_tenth'] or r['nonpositive'] for r in rows)
    assert result['noise9']['correlation'] > abs(result['noise9']['displaced_x'])


if __name__ == '__main__':
    main(sys.argv[1:])
