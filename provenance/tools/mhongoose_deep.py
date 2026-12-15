"""Check the frozen 32 arcsec apertures in two HI reductions per target."""
from pathlib import Path
import sys
import numpy as np
from eso_pair_sources import axes, hi_map, tracer, CONFIGS, RADII
from mhongoose_centres import SAMPLE, coordinates, read
from ngc1744_histories import save

TARGETS = {'J0031-22':(72,88),'J1106-14':(72,)}


def main(root,out,configs=CONFIGS):
    out.mkdir()
    maps,rings,checks,summary = [],[],[],[]
    for row in read(SAMPLE/'geometry.csv'):
        key = row['id']
        if key not in TARGETS:
            continue
        inc = float(row['inclination_deg'])
        rot = axes(inc,float(row['pa_deg']))
        origins = {k:coordinates(row,k) for k in ('survey','centre')}
        for cfg in configs:
            _,_,m,w,support = hi_map(root/key,cfg,origins,float(row['distance_mpc']))
            major,minor = m.pop('restoring_beam_arcsec')
            limit = 32*np.cos(np.deg2rad(inc))
            maps.append(dict(id=key,major=major,minor=minor,limit=limit,**m))
            for origin,p in origins.items():
                ok = tracer(w,support,p,rot)
                assert ok.shape==(13,11)
                rings.extend(dict(id=key,cfg=cfg,origin=origin,r=int(r),pairs=int(t.sum()),
                                  mask=''.join(str(int(x)) for x in t)) for r,t in zip(RADII,ok))
                for mid in TARGETS[key]:
                    indices = np.flatnonzero(np.isin(RADII,[mid-32,mid,mid+32]))
                    counts = ok[indices].sum(axis=1)
                    checks.append(dict(id=key,cfg=cfg,origin=origin,mid=mid,
                                       inner=counts[0],middle=counts[1],outer=counts[2],
                                       resolved=int(major<=limit),complete=int(ok[indices].all())))
        for mid in TARGETS[key]:
            group = [r for r in checks if r['id']==key and r['mid']==mid]
            assert len(group)==2*len(configs)
            summary.append(dict(id=key,mid=mid,resolved=sum(r['resolved'] for r in group),
                                complete=sum(r['complete'] for r in group),
                                accepted=int(all(r['resolved'] and r['complete'] for r in group))))
    assert len(checks)==6*len(configs) and len(rings)==52*len(configs)
    for name,table in [('maps',maps),('rings',rings),('checks',checks),('summary',summary)]:
        save(out/(name+'.csv'),table)
    print((out/'checks.csv').read_text(),end='')
    print((out/'summary.csv').read_text(),end='')


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
