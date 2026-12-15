"""Nested log-C1 comparisons using one regularized covariance per held corner."""
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from scipy.stats import rankdata


def features(c):
    assert np.min(c)>0 and np.isfinite(c).all()
    z = 2*np.log10(c)
    return np.concatenate([z.mean(-1,keepdims=True), (z@axis)[...,None],
                           -.5*np.diff(z,n=2,axis=-1)],axis=-1)


def predict(x,ref,L):
    def white(v):
        return np.linalg.solve(L,v.reshape(-1,L.shape[0]).T).T
    y = white(x)
    return np.stack([cdist(y,white(block)).min(1) for block in
                     (ref[:,0],ref[:,1:])],axis=1)


def save(name,rows):
    with (out/name).open('x',newline='') as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


src,prior,out = map(Path,sys.argv[1:4])
assert sys.argv[4:] in ([],['--ceilings'])
out.mkdir()
with prior.open() as f:
    old = list(csv.DictReader(f))
assert len(old)==4608
axis = np.arange(6)-2.5
axis /= axis@axis
assert np.linalg.matrix_rank(features(10**np.eye(6)))==6
sets = dict(bend=[2,3,4,5],shape=[1,2,3,4,5],full=list(range(6)),
            trend=[0,1],level=[0],slope=[1])
names = ['q','sphere','one','four']
folds,rocs,thresholds = [],[],[]
by_metric = {label:{} for label in sets}
rng = np.random.default_rng(1754679)
checked = 0
with np.load(src) as z:
    assert list(z['names'])==names and list(z['ages'])==[35,60,85]
    for tag in ('NA','R'):
        ref = features(np.stack([z[f'{tag}_{k}_ref'][:3,...,1] for k in (0,9)]))
        raw = np.stack([z[f'{tag}_{k}_trials'][...,1] for k in (0,9)])
        obs = features(raw)
        np.testing.assert_allclose(features(raw*1.3)[...,1:],obs[...,1:],atol=2e-14)
        for fold in range(4):
            test = np.arange(144)//36==fold
            cal = obs[:,:3,1][:,:,~test]
            e = (cal-cal.mean(2,keepdims=True)).reshape(-1,6)
            C = e.T@e/(6*107)
            C = .9*C+.1*np.diag(np.diag(C))
            x = obs[:,:,[0,2]][:,:,:,test].reshape(-1,6)
            order = rng.permutation(len(x))
            results = {}
            for label,use in sets.items():
                L = np.linalg.cholesky(C[np.ix_(use,use)])
                lib = ref[...,use]
                dc = predict(cal[...,use],lib,L).reshape(2,3,108,2)
                lim = np.sort(dc,axis=2)[:,:,103]
                th = np.array([lim[:,0,0].max(),lim[:,1:,1].max()])
                thresholds.append(dict(tag=tag,fold=fold,metric=label,q=th[0],halo=th[1]))
                d = predict(x[order][:,use],lib,L)[np.argsort(order)].reshape(2,4,2,36,2)
                results[label] = d
                assert np.isfinite(d).all()
                accept = d<=th
                margin = d[...,1]-d[...,0]
                for c,i,j in np.ndindex(2,4,2):
                    key = dict(tag=tag,centre=(0,9)[c],fold=fold,source=names[i],age=(35,85)[j])
                    side = int(i!=0)
                    by_metric[label].setdefault((key['age'],names[i]),[]).append(margin[c,i,j])
                    a,b = accept[c,i,j].T[[side,1-side]]
                    if label=='bend':
                        block = old[checked:checked+36]
                        assert all(all(str(v)==r[k] for k,v in key.items()) for r in block)
                        np.testing.assert_allclose(d[c,i,j],[[float(r['dq']),float(r['dh'])] for r in block],atol=1e-9,rtol=0)
                        np.testing.assert_array_equal(accept[c,i,j],[[int(r['q']),int(r['halo'])] for r in block])
                        checked += 36
                    counts = [int(v.sum()) for v in (a&~b,b&~a,a&b,~a&~b)]
                    folds.append(dict(**key,metric=label,correct=counts[0],wrong=counts[1],both=counts[2],neither=counts[3]))
                    if i:
                        ranks = rankdata(np.r_[margin[c,0,j],margin[c,i,j]])
                        auc = (ranks[:36].sum()-36*37/2)/36**2
                        rocs.append(dict(**key,metric=label,auc=auc))
            for small,big in [('bend','shape'),('shape','full'),('trend','full'),('level','trend'),('slope','trend')]:
                assert (results[small]<=results[big]+1e-9).all()
assert checked==4608
summary = []
for label in sets:
    for age in (35,85):
        for source in names:
            sub = [r for r in folds if (r['metric'],r['age'],r['source'])==(label,age,source)]
            count = {k:sum(r[k] for r in sub) for k in ('correct','wrong','both','neither')}
            assert len(sub)==16 and sum(count.values())==576
            scores = [r['auc'] for r in rocs if (r['metric'],r['age'],r['source'])==(label,age,source)]
            assert len(scores)==(0 if source=='q' else 16)
            summary.append(dict(metric=label,age=age,source=source,**count,
                                auc=np.mean(scores) if scores else '',
                                passed=int(count['correct']>=461 and count['wrong']<=28)))
save('summary.csv',summary)
save('folds.csv',folds)
save('roc.csv',rocs)
save('thresholds.csv',thresholds)
print('replayed',checked)
for label in sets:
    sub = [r for r in summary if r['metric']==label]
    print(label,'passed',sum(r['passed'] for r in sub),'correct',[r['correct'] for r in sub],
          'AUC',[round(float(r['auc']),3) for r in sub if r['auc']!=''])
if sys.argv[4:]:
    from ddo133_c1ceil import ceiling
    caps = []
    for label in sets:
        grouped = {k:np.concatenate(v) for k,v in by_metric[label].items()}
        assert len(grouped)==8
        for domain in ('all','35','85','four','sphere','one'):
            subset = {(age,name):v for (age,name),v in grouped.items()
                      if domain=='all' or domain==str(age) or (domain in names and name in ('q',domain))}
            row = ceiling(subset,label,domain)
            caps.append(row)
            if domain in ('all','four'):
                print('caps',label,domain,row['q_cap'],row['halo_cap'],row['all_pass'])
    save('ceilings.csv',caps)
