"""Injection tests and consistent kinematic and pressure tracers for DDO 168."""
from pathlib import Path
from multiprocessing import Pool
import sys
import numpy as np
from ddo168_components import estimate,classify,line
from ddo168_moments import read,write_table,fit,pressure,R,W


def injections(x):
    rng = np.random.default_rng(168)
    records = []
    with Pool(4) as pool:
        for rho in (0.,.5):
            for delta in (0,8,16,24,32):
                truth = np.array([15.,187.,8.,8. if delta else 0.,187.+delta,6.])
                y,J = line(x,truth)
                for j in range(6):
                    eps = np.eye(6)[j]*1e-5
                    test = (line(x,truth+eps)[0]-line(x,truth-eps)[0])/2e-5
                    np.testing.assert_allclose(test,J[:,j],atol=2e-8)
                z = rng.normal(size=(128,len(x)))
                for j in range(1,len(x)):
                    z[:,j] = rho*z[:,j-1]+np.sqrt(1-rho**2)*z[:,j]
                P = np.array(pool.map(estimate,[(x,t) for t in z+y],chunksize=8))
                for threshold in (10,25):
                    _,good,res = classify(P,threshold)
                    mu = np.sort(P[:,[4,7]],axis=1)
                    recovered = res&(np.max(abs(mu-truth[[1,4]]),axis=1)<3)
                    records.append(dict(rho=rho,delta=delta,threshold=threshold,n=len(P),
                                        gain=good.sum(),resolved=res.sum(),
                                        both_within_3=recovered.sum() if delta else ''))
    return records


def tracer(p,mode,cut):
    use,good,split = classify(p,cut)
    one = p[:,:3].copy()
    pair = p[:,3:9].reshape(-1,2,3)
    if mode!='single':
        score = pair[:,:,0]
        if mode=='flux':
            score = score*pair[:,:,2]
        one[split] = pair[split,score[split].argmax(1)]
    a,c,s = one.T
    return a*s,c,s


if __name__=='__main__':
    base,out = map(Path,sys.argv[1:])
    out.mkdir()
    ref = read(base/'ddo168_moments_1756264/products/summary.csv')
    z = np.load(base/'ddo168_components_1756387/products/fits.npz')
    P = z['params']
    write_table(out/'injections.csv',injections(z['velocity']))
    rows,profiles,counts,rejected = [],[],[],[]
    for cut in (10,25):
        masks = [classify(p,cut) for p in P]
        common = masks[0][0]&masks[1][0]
        s1,s2 = (d[2]&common for d in masks)
        counts.append(dict(cut=cut,common=common.sum(),NA=s1.sum(),R=s2.sum(),both=(s1&s2).sum()))
        for k,name in enumerate(('NA','R')):
            for inc in (46.5,57.,63.,69.):
                d = next(t for t in ref if t['map']==name and float(t['inc'])==inc)
                X,Y = z['x'],z['y']/np.cos(np.deg2rad(inc))
                r,t = np.hypot(X,Y),np.arctan2(Y,X)
                for phase in (-1,0,1,2,3):
                    idx = np.ones(len(X),bool) if phase<0 else z['phase']==phase
                    for mode in ('single','flux','peak'):
                        I,c,s = tracer(P[k],mode,cut)
                        I[~common] = 0
                        rot,_,cover,cond = fit(r[idx],t[idx],I[idx],c[idx],inc,.24,3)
                        if max(cond)>=6:
                            rejected.append(dict(cut=cut,map=name,inc=inc,phase=phase,mode=mode,
                                                 condition=max(cond),coverage=min(cover)))
                            continue
                        for h in (.25,.4):
                            dp,disp = pressure(r[idx],I[idx],s[idx],h)
                            assert min(rot**2+dp)>0
                            raw = W@np.log10(rot**2/R)
                            b = W@np.log10((rot**2+dp)/R)
                            key = dict(cut=cut,map=name,inc=inc,phase=phase,mode=mode,h=h)
                            rows.append(dict(**key,raw=raw,bend=b,coverage=min(cover),
                                             q_res=b-float(d['q']),h_res=b-float(d['halo'])))
                            for j,rad in enumerate(R):
                                profiles.append(dict(**key,r=rad,rotation=rot[j],disp=disp[j],
                                                     pressure_v2=dp[j],vc=np.sqrt(rot[j]**2+dp[j])))
    assert len(rows)+2*len(rejected)==480
    if rejected:
        write_table(out/"rejected.csv",rejected)
    write_table(out/'cases.csv',rows)
    write_table(out/'profiles.csv',profiles)
    write_table(out/'counts.csv',counts)
    summary = []
    for inc in sorted({d['inc'] for d in rows}):
        for mode in ('single','flux','peak'):
            for name in ('NA','R'):
                group = [d for d in rows if d['inc']==inc and d['mode']==mode and d['map']==name]
                full = [d['bend'] for d in group if d['phase']==-1]
                if not group:
                    continue
                summary.append(dict(inc=inc,mode=mode,map=name,n=len(group),
                                    full_min=min(full,default=""),full_max=max(full,default=""),
                                    min_bend=min(d['bend'] for d in group),max_bend=max(d['bend'] for d in group),
                                    min_res=min(min(d['q_res'],d['h_res']) for d in group),
                                    min_coverage=min(d['coverage'] for d in group)))
    write_table(out/'summary.csv',summary)
