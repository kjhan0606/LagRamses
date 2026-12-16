"""Check nested octet averages and isolate traced coarse sites."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from g480_bandrms import run
from lcdm_g434_trace_density import grid


def partition(root,inside):
    forecast = json.loads((root/'forecast.json').read_text())
    cells = (np.floor(256*np.loadtxt(root/'points.txt')).astype(int)+forecast['shift'])%256
    assert len(np.unique(cells,axis=0))==len(cells)==2930
    lookup = tuple(cells.T[::-1])
    assert inside[lookup].all()
    zones = np.zeros_like(inside,dtype=np.int8)
    with open('octets.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('level field scope parents parent_rms error_rms relative_error max_abs'.split())
        for i in (8,9,10):
            def read(level,name):
                a,o = grid(root/f'ics/level_{level:03d}'/name,49,level)
                meta = forecast['levels'][level-8]
                assert list(a.shape[::-1])==meta['size']
                np.testing.assert_array_equal(o,meta['origin'])
                return a,o
            m,o = read(i,'ic_refmap')
            fine,r = read(i+1,'ic_refmap')
            assert not np.any(r%2) and not np.any(np.array(fine.shape)%2)
            shape = np.array(fine.shape)//2
            lower = (r//2-o)[::-1]
            assert (lower>=0).all() and (lower+shape<=m.shape).all()
            box = tuple(slice(x,x+y) for x,y in zip(lower,shape))
            if i==8:
                zones[box] = 1
                zones[lookup] = 2
            w = 2**(i-8)
            traced = np.zeros(shape,dtype=bool)
            for start in (cells*w-r//2)[:,::-1]:
                assert (start>=0).all() and (start+w<=shape).all()
                traced[tuple(slice(x,x+w) for x in start)] = True
            assert traced.sum()==2930*w**3 and (m[box][traced]==1).all()
            for name in ('ic_deltab','ic_poscx','ic_poscy','ic_poscz','ic_velcx','ic_velcy','ic_velcz'):
                coarse = read(i,name)[0][box].astype(float)
                child = read(i+1,name)[0]
                mean = child.reshape(shape[0],2,shape[1],2,shape[2],2).mean(axis=(1,3,5),dtype=float)
                for key,sel in (('rectangle',slice(None)),('trace',traced)):
                    a = coarse[sel]
                    err = a-mean[sel]
                    norm = np.sqrt(np.mean(a*a))
                    rms = np.sqrt(np.mean(err*err))
                    assert norm>0 and np.isfinite(rms)
                    out.writerow([i,name,key,a.size,norm,rms,rms/norm,np.max(abs(err))])
    return zones,('outside_rectangle','rectangle_other','trace')


if __name__=='__main__':
    run(Path(sys.argv[1]),partition)
