"""How well can an unknown final angle absorb halo rotation history?"""
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from ngc1744_histories import read,save,R


def design(deg):
    x = np.deg2rad(2*np.atleast_1d(deg))
    return np.stack([np.ones_like(x),np.sin(x),np.cos(x),np.sin(2*x),np.cos(2*x)],axis=1)


def fit(angles,values):
    b,_,rank,_ = np.linalg.lstsq(design(angles),values,rcond=None)
    assert rank==5
    return lambda deg:design(deg)@b


def best(fn,target,columns):
    def loss(angle):
        return np.mean((fn(angle)[:,columns]-target[columns])**2,axis=1)
    grid = np.arange(0.,180.,.25)
    x = grid[np.argmin(loss(grid))]
    ans = minimize_scalar(lambda a:loss(a)[0],bounds=(x-.26,x+.26),method='bounded')
    assert ans.success and ans.fun<=loss(x)[0]+1.e-13
    return ans.x%180


def rms(x):
    return np.sqrt(np.mean(x*x))


def main():
    src = Path('provenance/results/ngc1744_inertial_1759139/products/rings.csv')
    groups = {}
    for r in read(src):
        if float(r['contrast']) and int(r['resolution'])==96:
            key = (r['case'],float(r['contrast']),float(r['angle']),int(float(r['omega'])))
            groups.setdefault(key,[]).append(r)
    angles = np.arange(8)*22.5
    grid = {}
    for k,rows in groups.items():
        np.testing.assert_array_equal([float(r['r']) for r in rows],R)
        grid[k] = np.array([[float(r[j]) for r in rows for j in cols]
                            for cols in [('model_c','model_s'),('live3c','live3s')]]).ravel()
    assert len(grid)==192
    density,third = slice(12),slice(12,24)
    rows = []
    for c in 'ABCD':
        for contrast in (.1,.2,.3):
            for w in (0,10):
                y = np.stack([grid[c,contrast,a,10-w] for a in angles])
                fn = fit(angles,y)
                for j,a in enumerate(angles):
                    keep = np.arange(8)!=j
                    hold = fit(angles[keep],y[keep])(a)[0]-y[j]
                    target = grid[c,contrast,a,w]
                    d = best(fn,target,density)
                    v = best(fn,target,third)
                    before = rms((y[j]-target)[third])
                    after = rms((fn(d)[0]-target)[third])
                    oracle = rms((fn(v)[0]-target)[third])
                    assert oracle<=after+1.e-8
                    rows.append(dict(case=c,contrast=contrast,omega=w,angle=a,
                        shift_density=(d-a+90)%180-90,shift_third=(v-a+90)%180-90,
                        before=before,after=after,oracle=oracle,retained=after/before,
                        density_before=rms((y[j]-target)[density]),density_after=rms((fn(d)[0]-target)[density]),
                        cv_density=rms(hold[density]),cv_third=rms(hold[third])))
    save(Path('matches.csv'),rows)
    summary = []
    for w in (0,10):
        for contrast in (.1,.2,.3):
            group = [r for r in rows if r['omega']==w and r['contrast']==contrast]
            assert len(group)==32
            med = {k:np.median([r[k] for r in group]) for k in
                   ('shift_density','shift_third','before','after','oracle','retained','density_before','density_after')}
            summary.append(dict(omega=w,contrast=contrast,**med,
                worst_ratio=max(r['retained'] for r in group),
                cv_third_max=max(r['cv_third'] for r in group),cv_density_max=max(r['cv_density'] for r in group)))
    save(Path('summary.csv'),summary)


if __name__=='__main__':
    main()
