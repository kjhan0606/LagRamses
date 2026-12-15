"""Check free-threshold separation with sky coordinates retained in A and C."""
from pathlib import Path
import sys
import numpy as np
from icpair import distance,read,save

def run(pm,joint):
    rows = []
    signals = read(joint/'signals.csv')
    for cases in ('ABC','AC'):
        sub = [v for v in signals if v['case'] in cases]
        assert len(sub)==8*len(cases)
        def values(label):
            return np.array([[float(v[label+str(r)]) for r in (152,168)] for v in sub])
        q = values('qumond')
        for control in ('empirical','local','nfw','16','17','18','all_meshes'):
            add = np.zeros((1,2))
            if control.isnumeric() or control=='all_meshes':
                add = 1e13*np.array([[float(v['b152']),float(v['b168'])] for v in read(pm/'bends.csv')
                                    if control=='all_meshes' or (v['level']==control and v['box']=='base')])
                assert len(add)==(108 if control=='all_meshes' else 12)
            h = values('nfw' if len(add)>1 else control)[:,None,:]+add
            g = (q[:,None,:]-h).reshape(-1,2)
            paired = distance(g,np.zeros((1,2)))
            # Use hull vertices to avoid constructing redundant linear programs.
            from scipy.spatial import ConvexHull
            y = h.reshape(-1,2)
            free = distance(q[ConvexHull(q).vertices],y[ConvexHull(y).vertices])
            assert free<=paired+1e-7
            rows.append(dict(cases=cases,control=control,paired=paired,free=free,
                             axis152=q[:,0].min()-y[:,0].max(),axis168=q[:,1].min()-y[:,1].max()))
            print(cases,control,round(paired,5),round(free,5),round(rows[-1]['axis152'],5))
    save('frames.csv',rows)

if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
