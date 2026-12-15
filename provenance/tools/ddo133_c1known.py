"""Optimistic known-condition linear discrimination from mock spectral fits."""
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata,norm


def evaluate(x):
    # QUMOND, halo by matched noise coordinates, 36 placements per corner.
    assert x.shape[:2]==(2,144)
    result = []
    for k in range(4):
        test = np.arange(144)//36==k
        train = x[:,~test]
        mu = train.mean(1)
        e = (train-mu[:,None]).reshape(-1,x.shape[-1])
        C = e.T@e/214
        V = .9*C+.1*np.diag(np.diag(C))
        w = np.linalg.solve(V,mu[0]-mu[1])
        assert np.isfinite(w).all()
        score = (x[:,test]-mu.mean(0))@w
        # Each member of the comparison uses a separate corner from training.
        auc = (rankdata(score.ravel())[:36].sum()-36*37/2)/36**2
        assert 0<=auc<=1
        d = np.sqrt(w@V@w)
        result.append(dict(corner=k,auc=auc,correct_q=int((score[0]>0).sum()),
                           correct_h=int((score[1]<0).sum()),d=d))
    return result


src,out = map(Path,sys.argv[1:])
out.mkdir()
rows = []
with np.load(src) as data:
    assert list(data['names'])==['q','sphere','one','four'] and list(data['ages'])==[35,60,85]
    for tag in ('NA','R'):
        for centre in (0,9):
            vals = data[f'{tag}_{centre}_trials']
            assert vals.shape==(4,3,144,6,7)
            assert np.min(vals[...,1])>0
            for a,age in [(0,35),(2,85)]:
                for i,source in enumerate(('sphere','one','four'),1):
                    x = vals[[0,i],a]
                    log = 2*np.log10(x[...,1])
                    bend = -.5*np.diff(log,n=2,axis=-1)
                    for metric,v in [('bend',bend),('full',log)]:
                        fits = evaluate(v)
                        for rec in fits:
                            rows.append(dict(tag=tag,centre=centre,age=age,source=source,metric=metric,**rec))
assert len(rows)==192
summary = []
target = norm.ppf(.95)+norm.ppf(.8)
for metric in ('bend','full'):
    for age in (35,85):
        for source in ('sphere','one','four'):
            block = [r for r in rows if (r['metric'],r['age'],r['source'])==(metric,age,source)]
            assert len(block)==16
            q,h = [sum(r['correct_'+i] for r in block) for i in ('q','h')]
            auc = np.mean([r['auc'] for r in block])
            d = np.median([r['d'] for r in block])
            print(metric,age,source,q,h,round(auc,4),round(d,4),round(d/target,4))
            summary.append(dict(metric=metric,age=age,source=source,correct_q=q,correct_h=h,
                                mean_auc=auc,median_train_d=d,relative_noise=d/target))
for file,records in [('summary',summary),('folds',rows)]:
    with (out/(file+'.csv')).open('x') as f:
        w = csv.DictWriter(f,fieldnames=records[0],lineterminator='\n')
        w.writeheader()
        w.writerows(records)
