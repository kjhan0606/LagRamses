"""Noisy residual recovery and cross-fitted decisions on DDO 133 spectral injections."""
from pathlib import Path
import csv
import sys
import numpy as np
from scipy.spatial.distance import cdist

origins=('p3','iorio')
maps=('robust','smoothed','normalized','natural')
laws=('qumond','nfw','dc14')
ages=(30,60,90)
beams=('NA','R')


def save(path,rows):
    with path.open('x') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def bend(c):
    assert np.isfinite(c).all() and c.min()>0
    return -np.diff(np.log10(c),n=2,axis=-1)


def feature(x):
    c=x[...,1]
    z=2*np.log10(c)
    tilt=np.arange(6)-2.5
    third=x[...,3:5].reshape(*z.shape[:-1],12)
    return np.concatenate([z.mean(-1,keepdims=True),(z@tilt/(tilt@tilt))[...,None],bend(c),third],axis=-1)


def paired(clean,noisy):
    # Q minus halo. Only the injected side is noisy.
    result=[]
    for (origin,gas,tag,age),block in noisy.items():
        y=clean[origin,gas,tag][:,age//10-1,:,1]
        for h in (1,2):
            true=bend(y[0])-bend(y[h])
            np.testing.assert_allclose(true,bend(y[0]/y[h]),atol=1.e-13)
            for i in (0,h):
                obs=bend(block[i,:,:,1])
                delta=obs-bend(y[h]) if i==0 else bend(y[0])-obs
                p=np.argmax(abs(true))
                hit=abs(delta).argmax(-1)==p
                same=delta*true>0
                result.append(dict(origin=origin,gas=gas,tag=tag,age=age,halo=laws[h],source=laws[i],
                                   signal=np.mean(true**2)**.5,error=np.mean((delta-true)**2)**.5,
                                   same=same.sum(),peak=hit.sum(),signed_peak=(hit&same[:,p]).sum(),
                                   all_sign=same.all(-1).sum(),positive_dot=(delta@true>0).sum()))
    return result


def distance(x,lib,L):
    def white(a):
        return np.linalg.solve(L,a.reshape(-1,len(L)).T).T
    y=white(x)
    return np.stack([cdist(y,white(group)).min(1) for group in lib],axis=-1)


def score(clean,noisy):
    rows=[]
    for tag in beams:
        for excluded in maps:
            train=[(o,g,tag) for o in origins for g in maps if g!=excluded]
            ref=np.stack([clean[key] for key in train])
            # Replace the two test ages by predictions interpolated in velocity.
            for i in (2,8):
                ref[:,:,i]=(ref[:,:,i-1]+ref[:,:,i+1])/2
            ref=feature(ref)
            cal=feature(np.stack([noisy[(*key,60)] for key in train]))
            test=feature(np.stack([noisy[o,excluded,tag,t] for o in origins for t in (30,90)]))
            for fold in range(4):
                held=np.arange(144)//36==fold
                for name,idx in [('bend',slice(2,6)),('C1',slice(0,6)),('third',slice(6,18)),('joint',slice(0,18))]:
                    x=cal[:,:,~held,idx]
                    d=x.shape[-1]
                    err=(x-x.mean(2,keepdims=True)).reshape(-1,d)
                    C=err.T@err/(18*107)
                    L=np.linalg.cholesky(.9*C+.1*np.diag(np.diag(C)))
                    lib=(ref[:,0,:,idx],ref[:,1:,:,idx])
                    dist=distance(x,lib,L).reshape(6,3,108,2)
                    cut=np.sort(dist,axis=2)[:,:,103]
                    limit=np.array([cut[:,0,0].max(),cut[:,1:,1].max()])
                    scores=distance(test[:,:,held,idx],lib,L).reshape(2,2,3,36,2)
                    assert np.isfinite(scores).all()
                    ok=scores<=limit
                    for c,j,i in np.ndindex(2,2,3):
                        a,b=ok[c,j,i].T[[int(i!=0),int(i==0)]]
                        rows.append(dict(origin=origins[c],gas=excluded,tag=tag,fold=fold,
                                         age=(30,90)[j],source=laws[i],metric=name,
                                         correct=sum(a&~b),wrong=sum(~a&b),both=sum(a&b),neither=sum(~a&~b)))
    return rows


def main(parent,held,out):
    out.mkdir()
    clean={}; noisy={}
    with np.load(parent) as ref,np.load(held) as x:
        assert len(x.files)==144
        for o in origins:
            for g in maps:
                for tag in beams:
                    clean[o,g,tag]=np.stack([ref[f'{o}_{g}_{law}_{tag}'] for law in laws])
                    for t in ages:
                        block=np.stack([x[f'{o}_{g}_{law}_{tag}_{t}'] for law in laws])
                        assert block.shape==(3,144,6,7)
                        noisy[o,g,tag,t]=block
    rows=paired(clean,noisy)
    assert len(rows)==192
    save(out/'residuals.csv',rows)
    for h in laws[1:]:
        for s in ('qumond',h):
            sub=[r for r in rows if r['halo']==h and r['source']==s]
            n=len(sub)*144
            def rms(k):
                return np.mean([r[k]**2 for r in sub])**.5
            print(h,s,n,rms('signal'),rms('error'),*[sum(r[k] for r in sub) for k in ('same','peak','signed_peak','all_sign','positive_dot')])
    folds=score(clean,noisy)
    assert len(folds)==1536
    save(out/'folds.csv',folds)
    summary=[]
    for name in ('bend','C1','third','joint'):
        for t in (30,90):
            for source in laws:
                sub=[r for r in folds if (r['metric'],r['age'],r['source'])==(name,t,source)]
                counts={k:sum(r[k] for r in sub) for k in ('correct','wrong','both','neither')}
                assert len(sub)==64 and sum(counts.values())==2304
                passed=int(counts['correct']>=.8*2304 and counts['wrong']<=.05*2304)
                summary.append(dict(metric=name,age=t,source=source,**counts,passed=passed))
                print(name,t,source,*counts.values(),passed)
    save(out/'summary.csv',summary)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
