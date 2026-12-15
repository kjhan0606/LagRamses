"""Locate mask edges relative to the actual coarse z=0 parent, before zoom evolution."""
from pathlib import Path
import json
import sys

import h5py
import numpy as np
from scipy.ndimage import distance_transform_cdt
from lcdm_g434_trace_density import grid


def reduce_blocks(dist,origin,scale):
    # Pad to full base cells. An absent fine cell has zero distance.
    left = origin[::-1] % scale
    right = -(left+dist.shape) % scale
    blocks = np.pad(dist, list(zip(left,right)))
    nz,ny,nx = np.array(blocks.shape)//scale
    blocks = blocks.reshape(nz,scale,ny,scale,nx,scale).min(axis=(1,3,5))
    start = origin[::-1]//scale
    result = np.zeros((256,)*3,dtype=blocks.dtype)
    result[tuple(slice(i,i+n) for i,n in zip(start,blocks.shape))] = blocks
    return result


def main(base,ref,src):
    summary = json.loads((ref/"summary.json").read_text())
    group, = [r for r in summary["candidates"] if r["group_id"]==434]
    with np.load(ref/"candidate_traces.npz") as data:
        ids = data["g434_r3_ids"]
        cells = data["g434_r3_cell_xyz"]
        ids2 = data["g434_r2_ids"]
    mapping = np.load(base/"analysis/dmo_lagrangian_id_1269366/cell_xyz_by_id.npy",mmap_mode="r")
    np.testing.assert_array_equal(mapping[ids-1],cells)
    radii = np.full(256**3,np.nan)
    with h5py.File(summary["parent_snapshot"],"r") as f:
        p = f["particles"]
        assert len(p["identity"])==len(radii)
        for start in range(0,len(radii),2**19):
            sl = slice(start,start+2**19)
            index = p["identity"][sl].astype(np.int64)-1
            assert index.min()>=0 and index.max()<len(radii)
            delta = np.stack([p[f"x_{a}"][sl] for a in (1,2,3)],axis=1)-group["center_box"]
            radii[index] = np.linalg.norm(delta-np.rint(delta),axis=1)
    assert np.isfinite(radii).all()
    radii *= 25/(summary["reference"]["parent_h0"]/100)/group["provisional_R200c_mpc"]
    for scale,expected in ((2,ids2),(3,ids)):
        np.testing.assert_array_equal(np.flatnonzero(radii<=scale)+1,np.sort(expected))
    # Scatter radii to the unshifted Lagrangian grid once.
    by_cell = np.full((256,)*3,np.nan)
    by_cell[tuple(mapping.T[::-1])] = radii
    assert np.isfinite(by_cell).all()
    previous = json.loads(Path("prior.json").read_text())
    shift = np.asarray(previous["shift_xyz"])
    by_cell = np.roll(by_cell,shift[::-1],axis=(0,1,2))
    results=[]
    for old in previous["levels"]:
        level=old["level"]
        mask,origin=grid(src/f"ics/level_{level:03d}/ic_refmap",99,level)
        dist=distance_transform_cdt(np.pad(mask==1,1),metric="chessboard")[1:-1,1:-1,1:-1]
        assert dist.shape == mask.shape
        blocks=reduce_blocks(dist,origin,2**(level-8))
        del dist
        near=by_cell<=3
        assert np.count_nonzero((blocks<=1)&near)==old["parent_blocks_touching_edge"]
        assert np.all(blocks[near]>0)
        rows=[]
        for limit in (1,2,3):
            selected=blocks[by_cell<=limit]
            rows.append(dict(r200=limit,parents=len(selected),min_layers=int(selected.min()-1),
                             touching=int((selected==1).sum()),below_four=int((selected<=4).sum())))
        results.append(dict(level=level,apertures=rows,nearest_incomplete_r200=float(by_cell[blocks==0].min()),
                            edge_r200=sorted(by_cell[near&(blocks==1)].tolist())))
    print(json.dumps(results,indent=2,allow_nan=False))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
