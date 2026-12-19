"""Lagrangian coverage of the registered gas apertures at initial CDM displacement."""
import json
import sys
from pathlib import Path

import numpy as np

from lcdm_g434_displaced import clearance, membership, stencil_margin, targets
from lcdm_g434_trace_density import grid


def fields(level):
    folder = Path("zoom/l/ics")/f"level_{level:03d}"
    mask, origin = grid(folder/"ic_refmap",99,level,box_mpc_h=100.)
    arrays = []
    for axis in "xyz":
        a,o = grid(folder/("ic_posc"+axis),99,level,box_mpc_h=100.)
        np.testing.assert_array_equal(o,origin)
        assert a.shape==mask.shape and np.isfinite(a).all()
        arrays.append(a)
    return mask,origin,arrays


def check(radius,meta,last,box,mask,origin,arrays,distance):
    centre=(np.array(meta["original_xyz"])+meta["shift_xyz"])%256
    offs=np.indices((2*radius+1,)*3).reshape(3,-1).T-radius
    cells=centre+offs[(offs**2).sum(axis=1)<=radius**2]
    assert len(cells)=={2:33,4:257}[radius]
    n=2**(last-8)
    sub=np.indices((n,n,n)).reshape(3,-1).T
    escaped=misses=0
    least=2**last
    max_shift=0.
    for c in cells:
        xyz=c*n+sub
        assert membership(mask,origin,xyz,2**last)[1].all()
        ix=tuple((xyz-origin).T[::-1])
        end,delta=targets(xyz,np.stack([a[ix] for a in arrays],axis=-1),box,2**last)
        escaped+=int((~membership(mask,origin,end,2**last)[1]).sum())
        margin=stencil_margin(distance,origin,xyz,delta,2**last)
        misses+=int((margin<0).sum())
        least=min(least,int(margin.min()))
        max_shift=max(max_shift,float(np.abs(delta).max()))
    # Bound incoming centres without assuming any AMR buffer. An unmarked
    # coarse cell may be subdivided by lagRamses. Count it anyway, making
    # this a conservative upper bound for the raw mask refinement policy.
    incoming={}
    for level in range(8,last):
        raw,o,pos=fields(level)
        assert np.isin(raw,[0.,1.]).all()
        factor=2**(level-8)
        reach=np.array([np.abs(p).max() for p in pos])*2**level/box
        pad=np.ceil(reach+1).astype(int)
        lo=cells.min(axis=0)*factor-pad
        hi=(cells.max(axis=0)+1)*factor+pad
        assert (lo>=o).all() and (hi<=o+raw.shape[::-1]).all()
        window=tuple(slice(i,j) for i,j in zip(lo-o,hi-o))
        candidates=np.argwhere(raw.T[window]==0)+lo
        ix=tuple((candidates-o).T[::-1])
        ends,_=targets(candidates,np.stack([p[ix] for p in pos],axis=-1),box,2**level)
        parent=ends//factor-centre
        hits=int(((parent**2).sum(axis=1)<=radius**2).sum())
        incoming[level]=dict(candidates=len(candidates),possible_incoming=hits,
                             guard_cells=pad.tolist())
    return dict(radius_parent=radius,particles=len(cells)*n**3,centre_misses=escaped,
                cic_misses=misses,min_spare_layers=least,peak_axis_displacement_cells=max_shift,
                coarse=incoming,possible_incoming=sum(d["possible_incoming"] for d in incoming.values()))


meta=json.loads(Path("zoom/summary.json").read_text())
last=max(map(int,meta["levels"]))
assert sys.argv[1:] in ([], ["q_PP"])
assert meta["site"] == (sys.argv[1] if sys.argv[1:] else "l_PP") and last in (13,14)
if meta["site"] == "q_PP":
    assert last == 14 and meta["original_xyz"] == [244, 168, 81]
box=256*float(np.fromfile("zoom/l/ics/level_008/ic_deltab","<f4",count=1,offset=16)[0])
box*=float(np.fromfile("zoom/l/ics/level_008/ic_deltab","<f4",count=1,offset=44)[0])/100
np.testing.assert_allclose(box,100.,rtol=1e-6)
mask,origin,arrays=fields(last)
assert int(mask.sum(dtype=np.int64))==meta["levels"][str(last)]["marked"]
distance=clearance(mask)
rows=[check(r,meta,last,box,mask,origin,arrays,distance) for r in ([2,4] if last==13 else [2])]
print(json.dumps(dict(last=last,box_mpc_h=box,apertures=rows),indent=2,allow_nan=False))
