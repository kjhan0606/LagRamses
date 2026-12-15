"""Cross-fitted local C1 recovery from paired synthetic DDO 133 spectra."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.spatial.distance import cdist


def features(c):
    # Four bends of log acceleration. A common radius or algebraic reference
    # cancels identically in the pairwise differences used below.
    assert np.isfinite(c).all() and np.min(c)>0
    return -.5*np.diff(2*np.log10(c),n=2,axis=-1)


def distances(x,lib,L):
    def whiten(a):
        return np.linalg.solve(L,a.reshape(-1,4).T).T
    flat = whiten(x)
    return np.stack([cdist(flat,whiten(block)).min(1) for block in
                     (lib[:,0],lib[:,1:])],axis=1)


def train(ref,cal):
    # cal [2 centres,3 families,108 placements,4 bends], age 60 only.
    assert cal.shape==(2,3,108,4) and ref.shape==(2,3,12,4)
    noise = cal-ref[:,:,5,None]
    centred = noise-noise.mean(2,keepdims=True)
    raw = centred.reshape(-1,4)
    C = raw.T@raw/(6*107)
    L = np.linalg.cholesky(.9*C+.1*np.diag(np.diag(C)))
    d = distances(cal,ref,L).reshape(2,3,108,2)
    # Use the same rank as the earlier m3 experiment.
    limits = np.sort(d,axis=2)[:,:,103]
    thresholds = np.array([limits[:,0,0].max(),limits[:,1:,1].max()])
    return L,thresholds


def classify(x,ref,L,thresholds):
    assert x.ndim==2 and x.shape[1]==4
    dist = distances(x,ref,L)
    return dist,dist<=thresholds


def save(name,rows):
    with (out/name).open('x',newline='') as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


src,out = map(Path,sys.argv[1:])
out.mkdir()
rng = np.random.default_rng(1754679)
names = ['q','sphere','one','four']
corners = np.repeat(np.arange(4),36)
rows,limits,decisions = [],[],[]
with np.load(src) as z:
    assert list(z['names'])==names and list(z['ages'])==[35,60,85]
    for tag in ('NA','R'):
        templ = np.stack([z[f'{tag}_{k}_ref'][...,1] for k in (0,9)])
        trials = np.stack([z[f'{tag}_{k}_trials'][...,1] for k in (0,9)])
        assert trials.shape==(2,4,3,144,6)
        ref = features(templ[:,:3])
        observed = features(trials)
        np.testing.assert_allclose(features(trials*10**np.linspace(-.1,.1,6)),observed,atol=2e-14)
        for fold in range(4):
            test = corners==fold
            cal = observed[:,:3,1][:,:,~test]
            L,th = train(ref,cal)
            limits.append(dict(tag=tag,fold=fold,q=th[0],halo=th[1],condition=np.linalg.cond(L@L.T)))
            x = observed[:,:,[0,2]][:,:,:,test].reshape(-1,4)
            order = rng.permutation(len(x))
            dist,accept = classify(x[order],ref,L,th)
            # Decisions are fixed before scoring with the injection keys.
            restore = np.argsort(order)
            d = dist[restore].reshape(2,4,2,36,2)
            ok = accept[restore].reshape(2,4,2,36,2)
            assert np.isfinite(d).all()
            for c,i,j in np.ndindex(2,4,2):
                side = int(i!=0)
                a,b = ok[c,i,j].T[[side,1-side]]
                key = dict(tag=tag,centre=(0,9)[c],fold=fold,source=names[i],age=(35,85)[j])
                counts = [int(v.sum()) for v in (a&~b,b&~a,a&b,~a&~b)]
                assert sum(counts)==36
                rows.append(dict(**key,correct=counts[0],wrong=counts[1],both=counts[2],neither=counts[3]))
                for p in range(36):
                    u,v = d[c,i,j,p]
                    decisions.append(dict(**key,placement=p,dq=u,dh=v,q=int(u<=th[0]),halo=int(v<=th[1])))
save('folds.csv',rows)
save('thresholds.csv',limits)
save('decisions.csv',decisions)
assert len(decisions)==4608
summary = []
for source in names:
    for age in (35,85):
        sub = [r for r in rows if r['source']==source and r['age']==age]
        total = {k:sum(r[k] for r in sub) for k in ('correct','wrong','both','neither')}
        assert len(sub)==16 and sum(total.values())==576
        passed = total['wrong']<=.05*576 and total['correct']>=.8*576
        print(source,age,*total.values(),passed)
        summary.append(dict(source=source,age=age,**total,passed=int(passed)))
save('summary.csv',summary)
