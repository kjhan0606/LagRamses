"""Check Group 480 trace positions and CIC support after displacement."""
import json
from pathlib import Path
import struct
import sys
import numpy as np
from lcdm_g434_displaced import membership, targets, clearance, stencil_margin
from lcdm_g434_trace_density import grid


def run(root, mapping):
    audit = json.loads((root/'audit.json').read_text())
    level = audit['levels'][-1]['level']
    z = audit['redshift']
    assert level in (11,12) and z in (49,99)
    side = 2**level
    w = side//256
    ref = Path('provenance/results/ngc1744_regions_1758353/products')
    ids = np.load(ref/'parent_ids.npz')
    base = ids['g480_r5']
    raw = np.load(mapping,mmap_mode='r')[base-1].astype(int)
    np.testing.assert_array_equal(raw,np.floor(256*np.loadtxt(root/'points.txt')))
    cells = (raw+audit['shift_xyz'])%256
    with (root/'ics/level_008/ic_deltab').open('rb') as f:
        h = struct.unpack('<i3i9fi',f.read(56))
    box = 256*h[4]*h[11]/100
    np.testing.assert_allclose(box,25,rtol=1.e-6)
    folder = root/f'ics/level_{level:03d}'
    mask,origin = grid(folder/'ic_refmap',z,level)
    fields = []
    for axis in 'xyz':
        v,offset = grid(folder/('ic_posc'+axis),z,level)
        np.testing.assert_array_equal(origin,offset)
        assert v.shape==mask.shape
        fields.append(v)
    distance = clearance(mask)
    children = np.indices((w,w,w)).reshape(3,-1).T
    chunks = []
    for group in np.array_split(cells,100):
        xyz = group[:,None,:]*w+children
        lookup = tuple(np.moveaxis(xyz-origin,-1,0)[::-1])
        assert membership(mask,origin,xyz,side)[1].all()
        target,delta = targets(xyz,np.stack([v[lookup] for v in fields],axis=-1),box,side)
        inside,marked = membership(mask,origin,target,side)
        margin = stencil_margin(distance,origin,xyz,delta,side)
        assert np.all(marked | (margin<0))
        chunks.append(np.column_stack([(~inside).sum(axis=1),(~marked).sum(axis=1),
            (margin<0).sum(axis=1),margin.min(axis=1),(margin<4).sum(axis=1),
            np.max(np.abs(delta),axis=(1,2))]))
    data = np.vstack(chunks)
    assert len(data)==len(base)==2930
    result = dict(level=level,box_mpc_h=box,regions={})
    for k in (3,4,5):
        selector = np.isin(base,ids[f'g480_r{k}'])
        assert selector.sum()==len(ids[f'g480_r{k}'])
        a = data[selector]
        result['regions'][k] = dict(parents=len(a),sites=len(a)*w**3,
            outside_rectangle=int(a[:,0].sum()),outside_mask=int(a[:,1].sum()),
            incomplete_cic=int(a[:,2].sum()),affected_parents=int((a[:,2]>0).sum()),
            minimum_layers=int(a[:,3].min()),below_four_layers=int(a[:,4].sum()),
            max_axis_cells=float(a[:,5].max()))
    np.savetxt('by_parent.csv',np.column_stack([base,data]),delimiter=',',
        header='id,outside_rectangle,outside_mask,incomplete_cic,minimum_layers,below_four,max_axis_cells',
        comments='',fmt=['%d']*6+['%.10g'])
    Path('displaced.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
