"""Check z=99 displacements and centred CIC stencils for the dwarf parent selections."""
import json
from pathlib import Path
import struct
import sys

import numpy as np

from lcdm_g434_displaced import clearance, membership, stencil_margin, targets
from lcdm_g434_trace_density import grid
from rar_dwarf_rank import write


def inspect(root, level, cells):
    audit = json.loads((root/'audit.json').read_text())
    assert audit['redshift']==99 and audit['points']==len(cells)
    np.testing.assert_array_equal((cells+.5)/256, np.loadtxt(root/'points.txt'))
    original = audit['levels'][-1]
    assert original['level']==level and original['uncovered']==0
    side = 2**level
    factor = side//256
    shifted = (cells.astype(int)+audit['shift_xyz'])%256
    with (root/'ics/level_008/ic_deltab').open('rb') as f:
        h = struct.unpack('<i3i9fi',f.read(56))
    box = 256*h[4]*h[11]/100
    np.testing.assert_allclose(box,25,rtol=1.e-6)
    folder = root/f'ics/level_{level:03d}'
    mask, origin = grid(folder/'ic_refmap',99,level)
    distance = clearance(mask)
    fields = []
    for axis in 'xyz':
        v, offset = grid(folder/f'ic_posc{axis}',99,level)
        assert v.shape==mask.shape
        np.testing.assert_array_equal(offset,origin)
        fields.append(v)
    children = np.indices((factor,)*3).reshape(3,-1).T
    total = len(children)
    assert original['trace_cells']==len(shifted)*total
    measures = []
    for start in range(0,len(cells),24):
        xyz = shifted[start:start+24,None,:]*factor + children
        assert membership(mask,origin,xyz,side)[1].all()
        index = tuple(np.moveaxis(xyz-origin,-1,0)[::-1])
        raw = np.stack([v[index] for v in fields],axis=-1)
        target, delta = targets(xyz,raw,box,side)
        in_rect, marked = membership(mask,origin,target,side)
        margin = stencil_margin(distance,origin,xyz,delta,side)
        # The host cell is one of the eight CIC corners.
        assert np.all((margin<0) | marked)
        pre = distance[index].min(axis=1)
        for j in range(len(raw)):
            measures.append(dict(parent_index=start+j, children=total,
                                 initial_margin=int(pre[j]),
                                 escaped=int((~marked[j]).sum()),
                                 outside_rectangle=int((~in_rect[j]).sum()),
                                 incomplete_cic=int((margin[j]<0).sum()),
                                 below_four=int((margin[j]<4).sum()),
                                 min_cic_layers=int(margin[j].min()),
                                 max_axis_shift=float(np.abs(delta[j]).max())))
    assert min(m['initial_margin'] for m in measures)==original['minimum_buffer_cells']
    return measures


def main(g,root,archive,out):
    level = {973:12,1059:11}[g]
    with np.load(archive) as data:
        ids = data[f'g{g}_ids']
        cells = data[f'g{g}_cells']
        subsets = {k:data[f'g{g}_'+k] for k in
                   ('r1_all','r1_disputed','r1_any','r2_any','r3_any','r4_any','hop_members','trace')}
    for i in (2,3,4):
        subsets[f'annulus_{i-1}_{i}'] = subsets[f'r{i}_any'] & ~subsets[f'r{i-1}_any']
    measures = inspect(root,level,cells)
    for row, particle in zip(measures,ids,strict=True):
        row['parent_id'] = int(particle)
    write(out/'parents.csv',measures)
    rows = []
    for label, take in subsets.items():
        selected = [m for m, use in zip(measures,take,strict=True) if use]
        if not selected:
            continue
        count = {k:sum(m[k] for m in selected) for k in
                 ('children','escaped','outside_rectangle','incomplete_cic','below_four')}
        assert 0 <= count['outside_rectangle'] <= count['escaped'] <= count['incomplete_cic']
        rows.append(dict(group=g,level=level,sample=label,parents=len(selected),**count,
                         complete_cic=count['children']-count['incomplete_cic'],
                         parents_incomplete=sum(m['incomplete_cic']>0 for m in selected),
                         min_initial_layers=min(m['initial_margin'] for m in selected),
                         min_cic_layers=min(m['min_cic_layers'] for m in selected),
                         max_axis_shift=max(m['max_axis_shift'] for m in selected)))
    for metric in ('children','escaped','incomplete_cic','below_four'):
        assert sum(r[metric] for r in rows if r['sample'].startswith('annulus_')
                   or r['sample']=='r1_any')==sum(r[metric] for r in rows if r['sample']=='trace')
    write(out/'groups.csv', rows)
    for r in rows:
        if r['sample'] in ('r1_all','trace'):
            print(r)


if __name__=='__main__':
    main(int(sys.argv[1]),*map(Path,sys.argv[2:]))
