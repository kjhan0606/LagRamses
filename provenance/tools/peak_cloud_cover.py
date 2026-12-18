"""Minimal dyadic splits needed to cover fixed particle supports at one stored epoch."""
from itertools import product
import json
from pathlib import Path
import numpy as np
from qumond_remap_fft import owner

root=Path("/gpfs/kjhan/RAR_QUMOND/runs/qumond_l8_half_from_1756061/l8/seed")
mesh=np.loadtxt(root/"composite_epoch_00028_leaf.tsv",usecols=range(6))
stars,sinks=[np.loadtxt(root/f"{tag}_epoch_00028.tsv",ndmin=2) for tag in ("particles","sinks")]
assert len(stars)==107952 and len(sinks)==1
pos=np.vstack([stars,sinks])[:,4:7]
assert np.isfinite(pos).all() and np.all((0<=pos)&(pos<1))
np.testing.assert_array_equal(mesh[:,5],2.**(-mesh[:,1]))
assert mesh[:,1].max()==8
ids=owner(mesh,256)
levels=mesh[:,1].astype(int)
report={"leaves":len(mesh),"stars":len(stars),"sinks":len(sinks),"widths":{}}
for target in range(3,9):
    n=2**target
    # Strictly positive overlaps with cells at the cloud level, excluding endpoint contacts.
    lo=np.floor(pos*n-.5).astype(int)
    hi=np.ceil(pos*n+.5).astype(int)-1
    assert np.all((hi-lo>=0)&(hi-lo<=1))
    violations=np.zeros(len(pos),bool)
    splits=set()
    for side in product((0,1),repeat=3):
        cells=np.where(side,hi,lo)%n
        actual=levels[ids[tuple((cells*(256//n)).T)]]
        violations|=actual<target
        for lev in range(int(levels.min()),target):
            ancestors=cells[actual<=lev]>>(target-lev)
            splits.update((lev,int(key)) for key in np.unique(np.ravel_multi_index(ancestors.T,(2**lev,)*3)))
    # Independently traverse all required ancestor paths from the occupied coarse cells.
    for lev,key in splits:
        xyz=np.array(np.unravel_index(key,(2**lev,)*3))
        base=levels[ids[tuple(xyz<<(8-lev))]]
        assert base<=lev
        if base<lev:
            assert (lev-1,np.ravel_multi_index(xyz>>1,(2**(lev-1),)*3)) in splits
    assert bool(splits)==bool(violations.any())
    if target==3:assert not splits
    report["widths"][256//n]=dict(stars=int(sum(violations[:-1])),sink=bool(violations[-1]),
        splits=len(splits),extra_leaves=7*len(splits),by_level={l:sum(i==l for i,k in splits) for l in range(3,target)})
print(json.dumps(report,indent=2))
