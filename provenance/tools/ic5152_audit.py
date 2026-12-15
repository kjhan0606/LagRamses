"""Summarize changes in the force samples, preserving each sky configuration."""
from pathlib import Path
import sys
import numpy as np
from lvhis_na import read,save
from n13bounds import optimum

def check(folder):
    head = (folder/'summary.txt').read_text().splitlines()[0]
    config = tuple(map(int,head.split()[-3:]))
    with np.load(folder/'fields.npz') as f:
        data = dict(f)
    table = read(folder/'screen.csv')
    angles = data['rays'][0]*np.pi/32
    unit = np.column_stack([np.cos(angles),np.sin(angles)])
    for row in table:
        source = row['origin']+'_'+row['ml']+'_'
        k, = np.flatnonzero(data['radius_arcsec'][:,1]==int(row['mid']))
        key = 'b' if row['frame']=='raw' else 'br'
        g = data[source+key][k]
        gap = np.max(abs(np.diff(np.log10(g),axis=1))) if np.min(g)>0 else np.inf
        np.testing.assert_allclose(gap,float(row['max_dex']),atol=1.e-12)
        np.testing.assert_allclose(optimum(g,unit)[0],float(row['optimum_dex']),atol=1e-7)
        assert (gap<=.05)==bool(int(row['passed']))
    return config,data

def main(paths):
    tests,results = [],[]
    for path in paths:
        config,data = check(path)
        tests.append(config)
        results.append(data)
    assert tests==[(16,128,4),(16,256,4),(32,256,4),(16,256,1)]
    groups = []
    for i,j,name in [(0,1,'mesh'),(0,2,'extent'),(1,3,'sampling')]:
        a,b = results[i],results[j]
        for origin in ('S4G','LVHIS'):
            for ml in (.5,.7):
                for field in ('b','q','br','qr'):
                    key = f'{origin}_{ml}_{field}'
                    for k,mid in enumerate([168,184]):
                        ref = b[key][k]
                        delta = a[key][k]-ref
                        groups.append(dict(test=name,origin=origin,ml=ml,field=field,mid=mid,
                                           delta_rms=np.linalg.norm(delta)/np.linalg.norm(ref),
                                           max_absolute=abs(delta).max()))
    save('sensitivity.csv',groups)
    print('cases',tests)
    for test in ('mesh','extent','sampling'):
        for field in ('b','q','br','qr'):
            vals = [r['delta_rms'] for r in groups if r['field']==field and r['test']==test]
            print(test,field,min(vals),max(vals))

if __name__=='__main__':
    main(list(map(Path,sys.argv[1:])))
