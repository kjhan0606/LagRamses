"""Compare blind NGC 1744 zoom footprints across centres and radial buffers."""
from configparser import ConfigParser
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.spatial import cKDTree

from dwarf_trace_all import sphere
from dwarf_zoom_regions import check_grids, geometry, covered
from rar_dwarf_rank import read, write


def main(snap, row_ids, mapping, parent, out):
    ref = Path(__file__).resolve().parents[1]/'results'
    check_grids(ref/'ddo47_buffer_1756732/products/region_4_4.ini',
                ref/'g1059_phase_1756836/products/lcdm_g1059_ic_1756774.txt', 12)
    selected = [int(r['group_id']) for r in read(parent/'shortlist.csv')
                if r['passes_screen']=='True']
    assert selected == [450,470,480,459,492]
    centers = {g['group_id']:g['centers'] for g in
               json.loads((parent/'center_sensitivity.json').read_text())['candidates']}
    with h5py.File(snap) as h:
        a = h['header'].attrs
        length = np.asarray(a['boxlen_ini']).item()*100/np.asarray(a['h0']).item()
        assert abs(length-25/.6736)<1e-5 and abs(np.asarray(a['aexp']).item()-1)<1e-8
        tree = cKDTree(np.column_stack([h['particles'][f'x_{j}'][:] for j in (1,2,3)]),
                      boxsize=1.)
    ids = np.load(row_ids).astype(np.int64)
    cell = np.load(mapping, mmap_mode='r')
    assert tree.n == len(ids) == len(cell) == 256**3
    rows, grids, data = [], {}, {}
    with np.load(parent/'candidate_traces.npz') as trace:
        for g in selected:
            cs = centers[g]
            assert len(cs)==5 and all(c['crossing_bracketed'] for c in cs)
            original = trace[f'g{g}_r3_ids']
            np.testing.assert_array_equal(cell[original-1], trace[f'g{g}_r3_cell_xyz'])
            previous = original
            for k in (3,4,5):
                sets = [sphere(tree,ids,np.array(c['center_box']),k*c['r200c_mpc']/length)
                        for c in cs]
                if k==3:
                    assert np.isin(sets[0], original).all()
                target = np.unique(np.concatenate([original]+sets))
                assert target.min()>=1 and target.max()<=len(cell)
                assert np.isin(previous,target).all()
                previous = target
                data[f'g{g}_r{k}'] = target
            for k in (3,4,5):
                key = f'g{g}_r{k}'
                cells = cell[data[key]-1]
                row = dict(group=g, radii=k, baseline=len(original), cells=len(cells),
                           n12_min=min(c['n200c_equiv'] for c in cs)*4096)
                rows.append(row)
                try:
                    config, shift, levels = geometry(cells,256,12)
                except ValueError as e:
                    if str(e) not in ('extended_trace','extended_ellipsoid','outside_domain'):
                        raise
                    row['status'] = str(e)
                    print(key, str(e))
                    continue
                cfg = ConfigParser()
                cfg.read_string(config)
                def xyz(name):
                    return np.fromstring(cfg['setup'][name],sep=',',dtype=np.float32).astype(float)
                center = xyz('region_ellipsoid_center')
                matrix = np.array([xyz(f'region_ellipsoid_matrix[{i}]') for i in range(3)])
                for radius in (3,4,5):
                    test = cell[data[f'g{g}_r{radius}']-1]
                    missed = int((~covered(test,4,center,matrix)).sum())
                    if radius<=k:
                        assert missed==0
                    row[f'miss_r{radius}'] = missed
                cache = sum(12+8*l['noise_side']**3 for l in levels)
                grafic = sum(12*(56+8*l['size'][2]+4*int(np.prod(l['size']))) for l in levels)
                side = levels[-1]['noise_side']
                row.update(status='forecast',side=side,array_GiB=8*side**3/2**30,
                           cache_GiB=cache/2**30,grafic_GiB=grafic/2**30,
                           total_GiB=(cache+grafic)/2**30)
                grids[key] = dict(shift=shift,levels=levels)
                (out/f'{key}.ini').write_text(config)
                print(key,len(cells),'miss5',row['miss_r5'],'side',side,
                      'array/cache+grafic GiB',round(row['array_GiB'],2),round(row['total_GiB'],2))
    assert len(rows)==15
    write(out/'sizing.csv',rows,list(dict.fromkeys(k for r in rows for k in r)))
    (out/'levels.json').write_text(json.dumps(grids,indent=2)+'\n')
    np.savez_compressed(out/'parent_ids.npz',**data)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
