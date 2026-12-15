"""Measure registration within the completed level caches before field comparisons."""
from pathlib import Path
import json
import sys
import numpy as np
from g480_pair import geometry, sample, metrics


def main(root, reference, output):
    points = np.loadtxt(root/'points.txt')
    cells = np.floor(256*points).astype(int)
    assert len(cells)==len(np.unique(cells,axis=0))==2930
    shift,levels = geometry(root)
    assert max(levels)==11
    parent = np.memmap(reference,mode='r',dtype='<f8',offset=12,shape=(512,)*3)
    expected = np.array([parent[tuple(slice(2*j,2*j+2) for j in c)] for c in cells])
    results = {}
    for i in range(8,12):
        current = sample(root,levels,cells,i)
        control = sample(root,levels,cells,i,1)
        row = dict(samples=current.size,mean=float(current.mean()),std=float(current.std()),
                   lag1=metrics(current,control)['correlation'])
        if i==9:
            row['periodic_parent'] = metrics(expected,current)
            row['offset_control'] = metrics(expected,control)['correlation']
        if i>8:
            w = 2**(i-9)
            coarse = current.reshape(len(cells),w,2,w,2,w,2).sum(axis=(2,4,6))/np.sqrt(8.)
            row['octet_sum'] = metrics(previous,coarse)
            row['octet_offset_control'] = metrics(previous_control,coarse)['correlation']
        results[i] = row
        previous,previous_control = current,control
    output.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    assert results[9]['periodic_parent']['correlation']>.95
    for i in range(9,12):
        r = results[i]
        assert r['octet_sum']['correlation']>abs(r['octet_offset_control'])


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
