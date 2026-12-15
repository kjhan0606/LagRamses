"""NGC 1744 density-selected histories across stellar reconstructions and damping."""
from multiprocessing import get_context
from pathlib import Path
import sys
import numpy as np
from ngc1744_pattern import run, check_grid, GRIDS
from ngc1744_histories import save, read, measure, distances, R

settings = [(c,d) for c in 'ABCD' for d in (0.,.5,1.)]


def worker(job):
    c,d,args = job
    audit,rings,summary = run(args,case=c,damping=d)
    return [dict(case=c,damping=d,**v) for v in audit], [dict(case=c,damping=d,**v) for v in rings]


def main(base,beam,out):
    out.mkdir()
    root = base/'ngc1744_centre_grids_1751504/products/fine'
    check_grid(root,GRIDS[1],check_grid(base/'ngc1744_centres_1751479/products',GRIDS[0]))
    tracer = base/'ngc1744_disc_1751472/measured/r00_t00.npz'
    jobs = [(c,d,('fine',root,w,tracer,beam,{},18)) for c,d in settings for w in (0,10,20)]
    with get_context('spawn').Pool(4) as pool:
        results = pool.map(worker,jobs,chunksize=1)
    for i,(name,count) in enumerate([('checks',1296),('rings',8208)]):
        rows = [v for result in results for v in result[i]]
        assert len(rows)==count
        save(out/(name+'.csv'),rows)
        original = read(base/'ngc1744_extended_1757797/products'/(name+'.csv'))
        baseline = [v for v in rows if v['case']=='A' and v['damping']==.5]
        for ref,v in zip([k for k in original if k['grid']=='fine'],baseline,strict=True):
            assert all(str(v[k])==s for k,s in ref.items())
    select(rows,out)


def select(rows,out,free=False,choices=settings):
    # Store each time series as a matrix over its six rings.
    bykey = {}
    for v in rows:
        if v['myr']:
            key = tuple(v[k] for k in ('case','damping','law','pattern','myr'))
            bykey.setdefault(key,[]).append(v)
    assert len(bykey)==108*len(choices)
    errors,vel = {},{}
    for k,group in bykey.items():
        np.testing.assert_array_equal([v['r'] for v in group],R)
        errors[k] = np.array([sum((v['model_'+j]-v['obs_'+j])**2 for j in 'cs') for v in group])
        vel[k] = np.array([[v['live'+s] for s in ('1','3c','3s')] for v in group])
        assert np.isfinite(vel[k]).all() and np.isfinite(errors[k]).all()
    rows,folds = [],[]
    for c,d in ([(v,'free') for v in 'ABCD'] if free else choices):
        lib = {law:[k for k in bykey if k[0]==c and k[2]==law and (free or k[1]==d)] for law in 'qh'}
        assert all(len(v)==(162 if free else 54) for v in lib.values())
        hold = []
        for omit in [-1,*range(6)]:
            mask = np.arange(6)!=omit
            test = ~mask if omit>=0 else mask
            q,h = [min(lib[l],key=lambda k:errors[k][mask].mean()) for l in 'qh']
            diff = measure(vel[q],vel[h],mask)[test]
            shape,third = distances(diff)
            rec = dict(case=c,damping=d,omitted=R[omit] if omit>=0 else 'none',
                       qw=q[3],qt=q[4],hw=h[3],ht=h[4],
                       qerr=np.sqrt(errors[q][test].mean()),herr=np.sqrt(errors[h][test].mean()),
                       shape=shape,third=third)
            if free:
                rec.update(q_drag=q[1],h_drag=h[1])
            folds.append(rec)
            if omit<0:
                best = rec.copy()
            else:
                hold.append(diff)
        best['held_shape'],best['held_third'] = distances(np.vstack(hold))
        for l in 'qh':
            best[l+'held'] = np.sqrt(np.mean([v[l+'err']**2 for v in folds[-6:]]))
        for pct in (10,25):
            def allowed(l):
                return [k for k in lib[l] if errors[k].mean()<=((1+pct/100)*best[l+'err'])**2]
            lower = min(distances(measure(vel[q],vel[h],np.ones(6,bool)))[1]
                        for q in allowed('q') for h in allowed('h'))
            best['min'+str(pct)] = lower
        rows.append(best)
        print(c,d,*[round(best[k],5) for k in ('qw','qt','hw','ht','qerr','herr','third','held_third',
                                               'held_shape','min10','min25','qheld','hheld')])
    save(out/'selected.csv',rows)
    save(out/'folds.csv',folds)


def replay(src,out):
    rows = read(src/'rings.csv')
    assert len(rows)==8208
    for v in rows:
        for k in v.keys()-{'grid','case','law'}:
            v[k] = int(v[k]) if k in ('pattern','myr') else float(v[k])
    check = out.with_name('replay')
    check.mkdir()
    select(rows,check)
    for f in ('selected.csv','folds.csv'):
        assert (check/f).read_bytes()==(src/f).read_bytes()
    out.mkdir()
    select(rows,out,free=True)


if __name__=='__main__':
    if sys.argv[1]=='--free':
        replay(*map(Path,sys.argv[2:]))
    else:
        main(*map(Path,sys.argv[1:]))
