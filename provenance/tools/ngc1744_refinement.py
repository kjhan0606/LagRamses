"""Numerical sensitivity of the undamped NGC 1744 tracer histories."""
from multiprocessing import get_context
from pathlib import Path
import sys
import numpy as np
from ngc1744_damping import select,run,check_grid,GRIDS,measure,distances,read,save

configs = {'fine':(1,96),'halfdt':(2,96),'medium':(2,48),'coarse':(4,24)}
choices = [(c,0.) for c in 'ABCD']


def task(job):
    label,c,args = job
    da,steps = configs[label]
    checks,rings,_ = run(args,case=c,damping=0.,spacing=da,steps=steps)
    return [[dict(mesh=label,case=c,damping=0.,**v) for v in data] for data in (checks,rings)]


def main(base,beam,out):
    out.mkdir()
    ref = base/'ngc1744_damping_1757954/products'
    root = base/'ngc1744_centre_grids_1751504/products/fine'
    check_grid(root,GRIDS[1],check_grid(base/'ngc1744_centres_1751479/products',GRIDS[0]))
    tracer = base/'ngc1744_disc_1751472/measured/r00_t00.npz'
    jobs = [(label,c,('fine',root,w,tracer,beam,{},18))
            for label in configs for c,_ in choices for w in (0,10,20)]
    with get_context('spawn').Pool(4) as pool:
        results = pool.map(task,jobs,chunksize=1)
    for j,name,count in [(0,'checks',1728),(1,'rings',10944)]:
        rows = [v for result in results for v in result[j]]
        assert len(rows)==count
        save(out/(name+'.csv'),rows)
        prior = [v for v in read(ref/(name+'.csv')) if float(v['damping'])==0.]
        for v,z in zip([v for v in rows if v['mesh']=='medium'],prior,strict=True):
            assert all(str(v[k])==s for k,s in z.items())
        if j==0:
            for label in configs:
                sub = [v for v in rows if v['mesh']==label]
                print('integration',label,max(v['depth'] for v in sub),
                      sorted(set(v['nominal'] for v in sub if v['myr']==180)),flush=True)
    summary,folds = [],[]
    tables = {}
    for label in configs:
        data = [v for v in rows if v['mesh']==label]
        tmp = out.parent/label
        tmp.mkdir()
        select(data,tmp,choices=choices)
        for name,table in [('selected',summary),('folds',folds)]:
            records = read(tmp/(name+'.csv'))
            if label=='medium':
                assert records==[v for v in read(ref/(name+'.csv')) if float(v['damping'])==0.]
            table.extend(dict(mesh=label,**v) for v in records)
        for v in data:
            key = tuple(v[k] for k in ('mesh','case','law','pattern','myr'))
            tables.setdefault(key,[]).append([v['live1'],v['live3c'],v['live3s'],v['model_c'],v['model_s']])
    save(out/'selected.csv',summary)
    save(out/'folds.csv',folds)
    changes = []
    full = np.ones(6,bool)
    for c,_ in choices:
        refrow, = [v for v in summary if v['case']==c and v['mesh']=='medium']
        previous = {}
        for label in ('coarse','medium','halfdt','fine'):
            q,h = [np.array(tables[label,c,l,int(refrow[l+'w']),int(refrow[l+'t'])]) for l in 'qh']
            diff = measure(q[:,:3],h[:,:3],full)
            previous[label] = (q,h,diff)
            for parent in {'coarse':[], 'medium':['coarse'], 'halfdt':['medium'], 'fine':['medium','halfdt']}[label]:
                u,v,old = previous[parent]
                def density(x):
                    return np.sqrt(np.sum(x[:,3:]**2)/6)
                row = dict(case=c,old=parent,new=label,third=distances(diff)[1],
                           third_old=distances(old)[1],vector_shift=distances(diff-old)[1],
                           q_shift=distances((q-u)[:,:3])[1],h_shift=distances((h-v)[:,:3])[1],
                           q_density=density(q-u),h_density=density(h-v))
                changes.append(row)
                print('change',c,parent,label,*[round(x,6) for x in list(row.values())[3:]])
    save(out/'changes.csv',changes)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
