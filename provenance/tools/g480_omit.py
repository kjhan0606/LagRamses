"""Sensitivity of the common-direction result to individual draws and light maps."""
import sys
from pathlib import Path
import numpy as np
from icpair import distance, read, save

def main(pm,joint):
    maps = read(joint/'signals.csv')[:24]
    assert [v['case'] for v in maps]==list('A'*8+'B'*8+'C'*8)
    q,n,e = [np.array([[float(v[k+str(r)]) for r in (152,168)] for v in maps])
             for k in ('qumond','nfw','empirical')]
    rows = []
    for label in ['empirical','smooth']+[f'{l}_{tag}' for l in (16,17,18) for tag in ('base','wide','aligned')]:
        offsets = np.zeros((1,2))
        if '_' in label:
            b = [v for v in read(pm/'bends.csv') if v['level']+'_'+v['box']==label]
            assert [int(v['trial']) for v in b]==list(range(12))
            offsets = 1e13*np.array([[float(v['b152']),float(v['b168'])] for v in b])
        d = (q-(e if label=='empirical' else n))[:,None,:]-offsets
        cuts = [('none',d)]
        if len(offsets)>1:
            cuts.extend((f'draw{i}',np.delete(d,i,axis=1)) for i in range(12))
        for term in ('case','option'):
            keys = np.array([v[term] for v in maps])
            cuts.extend((f'{term}_{k}',d[keys!=k]) for k in np.unique(keys))
        for cut,v in cuts:
            dist = distance(v.reshape(-1,2),np.zeros((1,2)))
            rows.append(dict(control=label,excluded=cut,distance=dist))
        print(label,[(v['excluded'],round(v['distance'],6)) for v in rows
                     if v['control']==label and (v['excluded']=='none' or (v['distance']>0)!=(rows[-len(cuts)]['distance']>0))])
    save('omissions.csv',rows)

if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
