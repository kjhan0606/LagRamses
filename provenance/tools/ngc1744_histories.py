"""Match NGC 1744 histories by HI quadrupole, never by observed velocities."""
import csv
import sys
from pathlib import Path
import numpy as np

R = np.arange(120,201,16)
X = np.column_stack((np.ones(6),R-R.mean()))
grids = ('base','fine','wide')


def read(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def save(file, rows):
    with file.open('x') as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def measure(q,h,train):
    # Match the C1 ratio only on training rings. Predict all three coefficients.
    scale = np.exp(X@np.linalg.lstsq(X[train],np.log(q[train,0]/h[train,0]),rcond=None)[0])
    return q-h*scale[:,None]


def distances(d):
    return np.sqrt(np.mean(d[:,0]**2)/2),np.sqrt(np.mean(d[:,1:]**2))


def main(src,out,blocks=9):
    assert blocks in (9,18)
    H = [(w,t) for w in (0,10,20) for t in range(10,10*blocks+1,10)]
    out.mkdir()
    entries = read(src/'rings.csv')
    keys = [(v['grid'],v['law'],int(v['pattern']),int(v['myr']),int(float(v['r']))) for v in entries]
    tab = dict(zip(keys,entries))
    assert len(tab)==len(entries)==108*(blocks+1)
    summary = read(src/'summary.csv')
    assert len(summary)==9*(blocks+1)
    full = np.ones(6,bool)
    selected, bounds, predictions = [], [], []
    for grid in grids:
        def matrix(law,w,t,cols):
            arr = np.array([[float(tab[grid,law,w,t,r][k]) for k in cols] for r in R])
            assert np.isfinite(arr).all()
            return arr
        obs = matrix('q',0,0,['obs_c','obs_s'])
        err,vel = {},{}
        for law in 'qh':
            for w,t in H+[(w,0) for w in (0,10,20)]:
                np.testing.assert_array_equal(matrix(law,w,t,['obs_c','obs_s']),obs)
                err[law,w,t] = np.sum((matrix(law,w,t,['model_c','model_s'])-obs)**2,axis=1)
                for tag in ('live','fixed'):
                    vel[tag,law,w,t] = matrix(law,w,t,[tag+k for k in ('1','3c','3s')])
        for row in summary:
            if row['grid']!=grid:
                continue
            w,t = int(row['pattern']),int(row['myr'])
            for law in 'qh':
                np.testing.assert_allclose(np.sqrt(err[law,w,t].mean()),float(row[law+'_density_error']),rtol=1e-12)
            for tag in ('live','fixed'):
                d = measure(vel[tag,'q',w,t],vel[tag,'h',w,t],full)
                np.testing.assert_allclose(distances(d),[float(row[tag+k]) for k in ('_shape','_third')],atol=1e-12)
        def choose(law,train):
            return min(H,key=lambda p:err[law,*p][train].mean())
        for omit in [-1,*range(6)]:
            train = np.arange(6)!=omit
            test = ~train if omit>=0 else full
            q,h = [choose(law,train) for law in 'qh']
            result = dict(grid=grid,omitted=R[omit] if omit>=0 else 'none')
            for law,p in zip('qh',(q,h)):
                result[law+'_pattern'],result[law+'_age'] = p
                result[law+'_error2'] = err[law,*p][test].mean()
            result['initial_error2'] = err['q',0,0][test].mean()
            for tag in ('live','fixed'):
                d = measure(vel[tag,'q',*q],vel[tag,'h',*h],train)
                result[tag+'_shape'],result[tag+'_third'] = distances(d[test])
                for i in np.flatnonzero(test):
                    predictions.append(dict(grid=grid,tag=tag,fit='held' if omit>=0 else 'all',
                                            r=R[i],d1=d[i,0],d3c=d[i,1],d3s=d[i,2]))
            selected.append(result)
            print(grid,result['omitted'],*q,*h,round(result['live_third'],4))
        folds = selected[-6:]
        print(grid,'pooled held',*[round(np.mean([v[k] for v in folds])**.5,5)
              for k in ('initial_error2','q_error2','h_error2')],
              *[round(np.mean([v[k]**2 for v in folds])**.5,5) for k in ('live_shape','live_third','fixed_third')])
        # Enumerate pairs for a sensitivity bound only. No model selection by velocity.
        for cut in (1.,1.05,1.1,1.25,'improved','all'):
            def allowed(law):
                e = {p:np.sqrt(err[law,*p].mean()) for p in H}
                if cut=='all':
                    return H
                if cut=='improved':
                    return [p for p in H if e[p]<np.sqrt(err[law,0,0].mean())]
                return [p for p in H if e[p]<=cut*min(e.values())]
            Q,L = allowed('q'),allowed('h')
            for tag in ('live','fixed'):
                pairs = [(distances(measure(vel[tag,'q',*q],vel[tag,'h',*h],full)),q,h) for q in Q for h in L]
                (shape,lo),q,h = min(pairs,key=lambda v:v[0][1])
                hi = max(v[0][1] for v in pairs)
                bounds.append(dict(grid=grid,tag=tag,cut=cut,nq=len(Q),nh=len(L),minimum=lo,maximum=hi,
                                   shape_at_min=shape,q_pattern=q[0],q_age=q[1],h_pattern=h[0],h_age=h[1]))
                if tag=='live':
                    print(grid,cut,len(Q),len(L),round(lo,5),round(hi,5),q,h)
    assert len(selected)==21 and len(bounds)==36 and len(predictions)==72
    save(out/'selected.csv',selected)
    save(out/'bounds.csv',bounds)
    save(out/'predictions.csv',predictions)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:3]),blocks=int(sys.argv[3]) if len(sys.argv)>3 else 9)
