"""Compare knowing only mass or only thickness on the same synthetic draws."""
import csv
from pathlib import Path
import sys
import numpy as np
from ddcappower import TAGS, CAPS, HEIGHTS, extend, write
from ddmock import simulations, classify
from ddslope import features

MODES = ('matched','pooled','mass_known','height_known')


def run(folder):
    rows = []
    for half,block,w,data in simulations(folder,extend):
        p = features(w)['slope']
        for kind,proj in [('slope',p),('level_slope',np.vstack([np.ones(7)/7,p])),('full',np.eye(7))]:
            z = {key:raw[:,0]@proj.T for key,raw in data.items()}
            for train,test in [('low','high'),('high','low')]:
                def combine(hs,tags,k):
                    return np.concatenate([z[h,(tag,k),train] for h in hs for tag in tags])
                mix = {}
                for k in (0,*CAPS):
                    mix[None,None,k] = combine(HEIGHTS,TAGS,k)
                    for h in HEIGHTS:
                        mix[h,None,k] = combine([h],TAGS,k)
                        for tag in TAGS:
                            mix[h,tag,k] = z[h,(tag,k),train]
                    for tag in TAGS:
                        mix[None,tag,k] = combine(HEIGHTS,[tag],k)
                for cap in CAPS:
                    for h in HEIGHTS:
                        for tag in TAGS:
                            for mode,(hh,tt) in zip(MODES,[(h,tag),(None,None),(None,tag),(h,None)],strict=True):
                                rates = classify(mix[hh,tt,0],mix[hh,tt,cap],
                                                 z[h,(tag,0),test],z[h,(tag,cap),test])
                                rows.append([half,block,train,test,h,tag,kind,mode,cap,*rates])
    with open('control.csv') as f:
        old = list(csv.reader(f))
    assert len(rows)==4320 and len(old)==2161
    assert old[1:]==[list(map(str,row)) for row in rows if row[7] in MODES[:2]]
    write('cases',' '.join(old[0]),rows)
    summary,paired,groups = [],[],[]
    for kind in ('slope','level_slope','full'):
        for cap in CAPS:
            index = {}
            for mode in MODES:
                subset = [row for row in rows if row[6:9]==[kind,mode,cap]]
                ids = [tuple(row[:6]) for row in subset]
                assert len(set(ids))==len(ids)==72
                index[mode] = {tuple(row[:6]):row[-1] for row in subset}
                a = np.array([row[9:] for row in subset])
                power = np.minimum(a[:,0],a[:,2])
                summary.append([kind,cap,mode,int(a[:,4].sum()),np.median(power),
                                int((power<.8).sum()),int((a[:,[1,3]].max(1)>.05).sum())])
                for h in HEIGHTS:
                    for tag in TAGS:
                        vals = [row[-1] for row in subset if row[4:6]==[h,tag]]
                        assert len(vals)==12
                        groups.append([kind,cap,mode,h,tag,sum(vals)])
            pairs = [(index['mass_known'][i],index['height_known'][i]) for i in index['matched']]
            paired.append([kind,cap,*[pairs.count(k) for k in [(1,1),(1,0),(0,1),(0,0)]]])
    write('summary','feature cap training pass median_recovery recovery_fail error_fail',summary)
    write('paired','feature cap both mass_only height_only neither',paired)
    write('groups','feature cap training height anchor pass',groups)


if __name__=='__main__':
    run(Path(sys.argv[1]))
