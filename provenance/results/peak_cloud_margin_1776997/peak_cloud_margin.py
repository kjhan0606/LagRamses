"""Coverage of particles currently centred on the finest cells, including prospective motion."""
from itertools import product
import json
import numpy as np
from peak_cloud_cover import pos, levels, ids, report

fine=levels[ids[tuple(np.floor(pos*256).astype(int).T)]]==8
assert fine[:-1].any()
for width in (1,2):
    n=256//width
    for pad in (0.,.5,1.):
        radius=.5+pad/width
        lo=np.floor(pos*n-radius).astype(int)
        hi=np.ceil(pos*n+radius).astype(int)-1
        bad=np.zeros(len(pos),bool)
        for off in product(range(int((hi-lo).max())+1),repeat=3):
            cell=np.minimum(lo+off,hi)%n
            bad|=levels[ids[tuple((cell*width).T)]]<(8 if width==1 else 7)
        if pad==0:
            assert bad[:-1].sum()==report['widths'][width]['stars']
        record=dict(width=width,pad=pad,stars=int(fine[:-1].sum()),bad=int((fine&bad)[:-1].sum()),
                    sink_on_finest=bool(fine[-1]),sink_bad=bool(bad[-1]))
        print(json.dumps(record))
