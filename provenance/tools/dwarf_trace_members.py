"""Resolve the projected zoom budget by actual parent membership at five centres."""
from pathlib import Path
import json
import sys

import h5py
import numpy as np
from scipy.spatial import cKDTree

from lcdm_z0_candidate_lagrangian_trace import tag_catalog
from lcdm_z0_center_sensitivity import periodic_delta
from rar_dwarf_rank import read, write


def width(cells):
    result = []
    for a in cells.astype(int).T:
        u = np.unique(a)
        result.append(257-int(np.diff(np.r_[u, u[0]+256]).max()))
    return result


def measure(base, out):
    a = base/'analysis'
    source = a/'dwarf_trace_all_1756982/products'
    cat = a/'dwarf_catalog_1756883'
    meta = json.loads((cat/'products/summary.json').read_text())
    box = meta['box_mpc_h']/meta['h']
    ids = np.load(cat/'converted/id_by_row.npy', mmap_mode='r')
    mapping = np.load(a/'dmo_lagrangian_id_1269366/cell_xyz_by_id.npy', mmap_mode='r')
    with h5py.File(meta['snapshot']) as f:
        p = f['particles']
        assert np.array_equal(ids,p['identity'][:]) and np.all(p['mass'][:]==1./256**3)
        xyz = np.column_stack([p[f'x_{i}'][:] for i in (1,2,3)]).astype(float)
    assert len(ids)==256**3 and ids.min()==1 and np.all(np.bincount(ids)[1:]==1)
    tree = cKDTree(xyz, boxsize=1.)
    tags, counts, _ = tag_catalog(cat/'groups.tag', len(ids))
    groups = {int(r['group_id']): r for r in read(source/'groups.csv') if r['passes']=='True'}
    assert set(groups)=={973,1059}
    profiles = {r['group_id']:r['centers'] for r in json.loads((source/'centers.json').read_text())}
    rows, blocks = [], {}
    with np.load(source/'traces.npz') as trace:
        for g in sorted(groups):
            hop = ids[tags==g]
            assert len(hop)==counts[g]
            key = f'g{g}_r4'
            whole = trace[key+'_ids']
            cells = trace[key+'_cell_xyz']
            np.testing.assert_array_equal(mapping[whole-1],cells)
            assert len(whole)==len(np.unique(whole))==int(groups[g]['count_r4'])
            members = {'hop_members':np.isin(whole,hop)}
            assert members['hop_members'].sum()==len(hop)
            for t in profiles[g]:
                center = np.asarray(t['center_box'])
                r = t['r200c_mpc']/box
                idx = np.asarray(tree.query_ball_point(center,4*r+1.e-12))
                dist = np.linalg.norm(periodic_delta(xyz[idx],center),axis=1)
                for m in (1,2,3,4):
                    sphere = ids[idx[dist<=m*r]]
                    name = f"r{m}_"+t['method']
                    members[name] = np.isin(whole,sphere)
                    assert members[name].sum()==len(sphere)
                    if m==1:
                        assert abs(len(sphere)-t['n200c_equiv'])<1.
                    if t['method']=='hop' and m in (2,3):
                        np.testing.assert_array_equal(np.union1d(sphere,hop),trace[f'g{g}_r{m}_ids'])
            for m in (1,2,3,4):
                stack = np.array([members[f"r{m}_"+t['method']] for t in profiles[g]])
                assert len(stack)==5
                members[f'r{m}_all'] = stack.all(axis=0)
                members[f'r{m}_any'] = stack.any(axis=0)
            assert (members['r4_any'] | members['hop_members']).all()
            members['trace'] = np.ones(len(whole), dtype=bool)
            members['hop_outside_4'] = ~members['r4_any']
            members['r1_disputed'] = members['r1_any'] & ~members['r1_all']
            blocks[f'g{g}_ids'] = whole
            blocks[f'g{g}_cells'] = cells
            for name, take in members.items():
                blocks[f'g{g}_'+name] = take
                n = int(take.sum())
                nx,ny,nz = width(cells[take]) if n else (0,0,0)
                rows.append(dict(group=g, sample=name, parent_count=n, L11_children=n*8**3,
                                 L12_children=n*16**3, nx=nx, ny=ny, nz=nz,
                                 outside_hop=int((take & ~members['hop_members']).sum())))
                if name=='trace':
                    assert [nx,ny,nz]==[int(groups[g][k]) for k in ('nx','ny','nz')]
            print(g, 'inside all or any R200c, HOP only beyond 4, total',
                  *(members[k].sum() for k in ['r1_all','r1_any','hop_outside_4','trace']))
    write(out/'counts.csv',rows)
    np.savez_compressed(out/'blocks.npz',**blocks)


if __name__=='__main__':
    measure(*map(Path,sys.argv[1:]))
