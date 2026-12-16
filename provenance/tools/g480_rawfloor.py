"""Screen raw Group 480 gas ICs for the initial density floor, before AMR."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from lcdm_g434_trace_density import grid,traced


def measure(level,scope,d):
    x = 1.+d.astype(float)
    assert np.isfinite(x).all() and x.size
    added = np.maximum(.1-x,0)
    low = x<.1
    assert np.isclose(np.sum(x+added)-np.sum(x),added.sum(),rtol=1e-7,atol=1e-7)
    return [level,scope,x.size,x.min(),(x<=0).sum(),low.sum(),added.sum()/8**level,
            added.sum()/x.sum()]


def run(root):
    audit = json.loads((root/'audit.json').read_text())
    cells = (np.floor(np.loadtxt(root/'points.txt')*256).astype(int)+audit['shift_xyz'])%256
    rows = []
    for row in audit['levels']:
        i = row['level']
        base = root/f'ics/level_{i:03d}'
        z = audit['redshift']
        assert z in (49,99)
        d,o = grid(base/'ic_deltab',z,i)
        mask,p = grid(base/'ic_refmap',z,i)
        np.testing.assert_array_equal(o,p)
        for key,field in [('gas',d),('marked',d[mask==1]),
                          ('trace',traced(mask,d,o,cells,width=2**(i-8)))]:
            r = measure(i,key,field)
            if key in row:
                assert r[2]==row[key]['count'] and r[4]==row[key]['nonpositive']
            rows.append(r)
    last = audit['levels'][-1]['level']
    assert last in (11,12) and [r['level'] for r in audit['levels']]==list(range(8,last+1))
    assert len(rows)==3*(last-7)
    with open('summary.csv','w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('level scope cells min_relative nonpositive below_floor box_baryon_fraction local_fraction'.split())
        w.writerows(rows)


if __name__=='__main__':
    run(Path(sys.argv[1]))
