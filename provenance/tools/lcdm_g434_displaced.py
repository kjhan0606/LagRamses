"""Sample the raw L12 mask at displaced z99 CDM trace positions."""
import json
from pathlib import Path
import struct
import sys

import numpy as np
from lcdm_g434_trace_density import grid


def membership(mask, origin, target, side):
    local = target % side - origin
    inside = ((local>=0) & (local<mask.shape[::-1])).all(axis=-1)
    marked = np.zeros_like(inside)
    marked[inside] = mask[tuple(local[inside].T[::-1])] == 1
    return inside, marked


def targets(indices, raw, box, side):
    if not np.isfinite(raw).all() or not np.isfinite(box) or box<=0:
        raise ValueError("Bad displacements or box")
    # Slab reader rounds each normalised displacement to real(4).
    delta = (raw.astype(float)/box).astype(np.float32).astype(float)*side
    return np.floor(indices+0.5+delta).astype(int), delta


def run(root):
    shift = json.loads((root/"geometry_z99.json").read_text())["domain_shift_base_cells_xyz"]
    trace = np.loadtxt(root/"g434/points.txt")
    if trace.shape!=(2196,3) or not ((trace>=0)&(trace<1)).all():
        raise ValueError("Invalid trace")
    cells = (np.floor(trace*256).astype(int)+shift)%256
    if len(np.unique(cells,axis=0))!=len(cells):
        raise ValueError("Duplicate parent")
    with (root/"ics/level_008/ic_deltab").open("rb") as f:
        header = struct.unpack("<i3i9fi", f.read(56))
    box = 256*header[4]*header[11]/100
    np.testing.assert_allclose(box,25,rtol=1e-6)
    folder = root/"ics/level_012"
    mask, origin = grid(folder/"ic_refmap",99)
    fields = []
    for axis in "xyz":
        v, offset = grid(folder/("ic_posc"+axis),99)
        np.testing.assert_array_equal(origin,offset)
        if v.shape!=mask.shape:
            raise ValueError("Mismatched footprint")
        fields.append(v)
    children = np.indices((16,16,16)).reshape(3,-1).T
    escaped = outside = parents = 0
    peak = 0.
    for chunk in np.array_split(cells,72):
        xyz = chunk[:,None,:]*16+children
        if not membership(mask,origin,xyz,4096)[1].all():
            raise ValueError("Incomplete initial footprint")
        lookup = tuple(np.moveaxis(xyz-origin,-1,0)[::-1])
        target, delta = targets(xyz,np.stack([v[lookup] for v in fields],axis=-1),box,4096)
        inside, marked = membership(mask,origin,target,4096)
        escaped += int((~marked).sum())
        parents += int((~marked).any(axis=1).sum())
        outside += int((~inside).sum())
        peak = max(peak,float(np.abs(delta).max()))
    return dict(box_mpc_h=box, trace_parents=len(cells), children=len(cells)*4096,
                outside_mask=escaped, parents_with_misses=parents, outside_rectangle=outside,
                max_axis_shift_L12_cells=peak, scope="Raw L12 mask at displaced IC centres only")


if __name__=="__main__":
    print(json.dumps(run(Path(sys.argv[1])),indent=2,allow_nan=False))
