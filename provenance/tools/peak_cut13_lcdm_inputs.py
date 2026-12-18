"""Verify common compact LCDM apertures and project particle counts after truncation."""
import json
from pathlib import Path
import numpy as np
from lcdm_g434_trace_density import grid
from lcdm_peak_l13_gate import buffered_grids

old=json.loads(Path('prior/matched.json').read_text())
assert old['finest_ic']==14 and old['box_mpc_h']==100.
old.update(finest_ic=13,truncated_from=14,l14_children=old.pop('14')['marked_cells'])
Path('matched.json').write_text(json.dumps(old,indent=2)+'\n')
grids=buffered_grids()
counts={i:8*g-grids.get(i+1,0) for i,g in grids.items()}
assert sum(v*8**(13-i) for i,v in counts.items())==8**13 and min(counts.values())>0
assert counts[13]>=old['13']['marked_cells']
mask,o=grid(Path('ic13/ic_refmap'),99,13,box_mpc_h=100.)
hi,p=grid(Path('prior/ic14/ic_refmap'),99,14,box_mpc_h=100.)
assert not (p%2).any() and not (np.array(hi.shape)%2).any()
start=p[::-1]//2-o[::-1]
shape=np.array(hi.shape)//2
assert (start>=0).all() and (start+shape<=mask.shape).all()
sl=tuple(slice(i,i+j) for i,j in zip(start,shape))
marked=mask[sl]==1
assert marked.sum()==old['13']['marked_cells']
report={}
for name in ('refmap','deltab','velbx','velby','velbz','velcx','velcy','velcz','poscx','poscy','poscz'):
    a,u=grid(Path('ic13/ic_'+name),99,13,box_mpc_h=100.)
    b,v=grid(Path('prior/ic14/ic_'+name),99,14,box_mpc_h=100.)
    assert np.array_equal(u,o) and np.array_equal(v,p) and a.shape==mask.shape and b.shape==hi.shape
    x=a[sl][marked].astype(float)
    y=np.zeros_like(x)
    for shift in np.ndindex(2,2,2):
        z=b[tuple(slice(k,None,2) for k in shift)]
        if name=='refmap':
            np.testing.assert_array_equal(z,marked)
        y+=z[marked]*.125
    assert np.isfinite(x).all() and np.isfinite(y).all()
    report[name]=dict(relative_l2=np.linalg.norm(x-y)/np.linalg.norm(y),max_abs=np.max(abs(x-y)))
print(json.dumps(dict(grids=grids,cdm_by_level=counts,total=sum(counts.values()),fields=report),indent=2,allow_nan=False))
