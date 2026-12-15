"""Measure the complete cubic refinement buffer of traced cells in GRAFIC masks."""
from itertools import product
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy.ndimage import distance_transform_cdt
from lcdm_g434_trace_density import grid


def margin(mask, origin, cells, base, level, shift, point_level):
    if not base <= point_level <= level:
        raise ValueError("Invalid hierarchy")
    if not np.issubdtype(cells.dtype,np.integer) or cells.ndim!=2 or cells.shape[1]!=3 or not len(cells):
        raise ValueError("Expected nonempty integer XYZ lattice")
    if np.any(cells<0) or np.any(cells>=2**point_level) or len(np.unique(cells,axis=0))!=len(cells):
        raise ValueError("Invalid or repeated point")
    width = 2**(level-point_level)
    registered = (cells.astype(np.int64)+shift*2**(point_level-base)) % 2**point_level
    starts = registered*width-origin
    if np.any(starts<0) or np.any(starts+width>mask.shape[::-1]):
        raise ValueError("Incomplete GRAFIC rectangle")
    if not ((mask==0)|(mask==1)).all():
        raise ValueError("Non-binary mask")
    # The file edge is a conservative boundary even if the physical box wraps.
    dist = distance_transform_cdt(np.pad(mask==1,1),metric="chessboard")[1:-1,1:-1,1:-1]
    assert dist.shape == mask.shape
    minima = np.empty(len(cells),dtype=int)
    counts = np.zeros(5,dtype=np.int64)
    for i, start in enumerate(starts):
        block = dist[tuple(slice(x,x+width) for x in start[::-1])]
        minima[i] = block.min()-1
        for j,t in enumerate((0,1,2,4,8)):
            counts[j] += np.count_nonzero(block<=t)
    return dict(level=level,trace_cells=len(cells)*width**3,minimum_buffer_cells=int(minima.min()),
                parent_blocks_touching_edge=int((minima<=0).sum()),uncovered=int(counts[0]),
                fewer_than_layers=dict(zip(("1","2","4","8"),map(int,counts[1:]))))


def audit(root, points, base, last, z):
    shifts = re.findall(r"Domain will be shifted by \(\s*(-?\d+),\s*(-?\d+),\s*(-?\d+)\)",
                        (root/"music.log").read_text())
    if len(shifts)!=1:
        raise ValueError("Missing or ambiguous base shift")
    shift = np.array(shifts[0],dtype=np.int64)
    xyz = np.loadtxt(points,ndmin=2)
    cells = np.floor(xyz*2**base).astype(np.int64)
    np.testing.assert_allclose(xyz,(cells+.5)/2**base,atol=1.e-11,rtol=0)
    lifted = (2*cells[:,None,:]+np.array(list(product(range(2),repeat=3)))).reshape(-1,3)
    results = []
    for level in range(base,last+1):
        mask, origin = grid(root/f"ics/level_{level:03d}/ic_refmap",z,level)
        measured = margin(mask,origin,cells,base,level,shift,base)
        if level>base:
            check = margin(mask,origin,lifted,base,level,shift,base+1)
            for key in ("trace_cells","minimum_buffer_cells","uncovered","fewer_than_layers"):
                assert measured[key]==check[key],key
        results.append(measured)
    return dict(shift_xyz=shift.tolist(),base=base,redshift=z,points=len(cells),levels=results)


if __name__=="__main__":
    root, points, base, last, z = sys.argv[1:]
    report = audit(Path(root),Path(points),int(base),int(last),int(z))
    print(json.dumps(report,indent=2))
