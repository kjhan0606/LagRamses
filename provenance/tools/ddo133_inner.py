"""Invert the response to a single coherent inner velocity component in DDO 133."""
from itertools import product
from pathlib import Path
import sys
import numpy as np
from ddo133_response import (ALL, COLUMNS, ML, MESHES, OFFSETS, PEAK, R,
                             SOURCES, TRIP, OUTER, bend, data, write_csv)

LIMIT = 10.  # numerical search interval in km/s, no prior on gas motion
I,J,K = TRIP[PEAK]-OUTER[0]
T = np.log(R[J]/R[I])/np.log(R[K]/R[I])
WEIGHT = np.array([T-1.,1.,-T])


def solve(v, l, target):
    """Return shifts reaching the desired bend, and NaN if outside the interval."""
    x = v[...,[I,J,K]]
    a = l[...,[I,J,K]]
    endpoints = [x-LIMIT*a,x+LIMIT*a]
    if any(not np.isfinite(y).all() or np.min(y)<=0 for y in endpoints):
        raise ValueError("Invalid projected speed in search interval")
    # Bound each derivative over the full interval before using monotonicity.
    if np.any(np.maximum(*(WEIGHT*a/y for y in endpoints)).sum(axis=-1)>=0):
        raise ValueError("Bend is not demonstrably decreasing")
    def difference(dx):
        return 2*(np.log10(x+dx[...,None]*a)*WEIGHT).sum(axis=-1)-target
    low,high = np.full_like(target,-LIMIT),np.full_like(target,LIMIT)
    bracketed = (difference(low)>=0)&(difference(high)<=0)
    for _ in range(46):
        mid = .5*(low+high)
        left = difference(mid)>0
        low,high = np.where(left,mid,low),np.where(left,high,mid)
    np.testing.assert_allclose(difference(mid)[bracketed],0.,atol=5.e-13)
    return np.where(bracketed,mid,np.nan)


def measure(x,y,l,ids):
    before = bend(x)-bend(y)
    shift = solve(x,l,bend(y)[...,PEAK])
    valid = np.isfinite(shift)
    small = np.abs(shift)<=1.
    trial = x+np.where(valid,shift,0.)[...,None]*l
    after = bend(trial)-bend(y)
    np.testing.assert_allclose(after[valid][:,PEAK],0.,atol=5.e-13)
    worst = np.max(np.abs(after),axis=-1)
    if valid.any():
        i,j = np.unravel_index(np.nanargmin(abs(shift)),shift.shape)
        best = [ids[i],OFFSETS[j][0],OFFSETS[j][1],shift[i,j],before[i,j,PEAK],
                worst[i,j],worst[valid].min()]
    else:
        best = [None]*7
    return dict(pairs=shift.size,within_1=int(small.sum()),within_5=int((abs(shift)<=5.).sum()),
                within_10=int(valid.sum()),source_id=best[0],ds=best[1],dc=best[2],
                signed_min_kms=best[3],initial_dex=best[4],joint_at_min_dex=best[5],
                joint_min_after_dex=best[6])


def run(root,job,out):
    out.mkdir()
    fields,witnesses = data(root,job)
    response = {(r["origin"],int(r["pa"]),r["beam"],float(r["cut_kpc"]),float(r["ring"])):
                float(r["inner_response"]) for r in witnesses}
    rows = []
    for mesh,beam,cut,ml in product(MESHES,("robust","natural","extra"),(1.78,1.85),ML):
        ids = np.array([i for i,s in enumerate(SOURCES) if s[0]==ml])
        l = np.array([[response[origin,pa,beam,cut,r] for r in R]
                      for m,origin,pa,light,gas in (SOURCES[i] for i in ids)])[:,None,:]
        v = fields[mesh,"assigned"][ids,ALL.index(beam),0]
        for halo,cols in COLUMNS.items():
            q,h = np.broadcast_arrays(v[:,:1],v[:,cols])
            for changed,x,y in (("qumond",q,h),("halo",h,q)):
                result = measure(x,y,l,ids)
                rows.append(dict(mesh=mesh,beam=beam,cut_kpc=cut,ml=ml,halo=halo,
                                 changed=changed,**result))
    if len(rows)!=216:
        raise ValueError("Incomplete inversion")
    write_csv(out/"sensitivity.csv",rows)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
