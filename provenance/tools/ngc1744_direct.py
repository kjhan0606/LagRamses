"""Reintegrate each density-matched angle, with no velocity tuning."""
from pathlib import Path
from multiprocessing import get_context
import sys
import numpy as np
from ngc1744_histories import read,save,R
from ngc1744_inertial import worker, W


def model(job):
    base,beam,c,a,contrast,w = job
    return worker((base,beam,c,a,96),only=(contrast,w))


def data(rows):
    np.testing.assert_array_equal([float(r['r']) for r in rows],R)
    return np.array([[float(r[k]) for k in ('model_c','model_s','live3c','live3s')] for r in rows])


def rms(x):
    return np.sqrt(np.mean(x*x))


def main(base,beam,out):
    out.mkdir()
    target = {}
    for r in read(base/'ngc1744_inertial_1759139/products/rings.csv'):
        if int(r['resolution'])==96:
            k = (r['case'],float(r['angle']),float(r['contrast']),float(r['omega']))
            target.setdefault(k,[]).append(r)
    table = read(base/'ngc1744_phasefit_1759160/matches.csv')
    inputs = []
    for r in table:
        angle = (float(r['angle'])+float(r['shift_density']))%180
        inputs.append((base,beam,r['case'],angle,float(r['contrast']),W-float(r['omega'])))
    assert len(inputs)==len(set(inputs))==192
    with get_context('spawn').Pool(8) as pool:
        results = pool.map(model,inputs,chunksize=1)
    summary,compare,allrows,tests = [],[],[],[]
    for j,(args,(rings,checks),r) in enumerate(zip(inputs,results,table,strict=True)):
        _,_,c,a,contrast,w = args
        orig = float(r['angle'])
        truth = data(target[c,orig,contrast,W-w])
        old = data(target[c,orig,contrast,w])
        new = data(rings)
        before = rms((old-truth)[:,2:])
        after = rms((new-truth)[:,2:])
        np.testing.assert_allclose(before,float(r['before']),atol=1.e-12)
        compare.append(dict(id=j,case=c,omega=W-w,angle=orig,contrast=contrast,
            shift=float(r['shift_density']),before=before,after=after,retained=after/before,
            interpolation_error=abs(after-float(r['after'])),
            density_before=rms((old-truth)[:,:2]),density_after=rms((new-truth)[:,:2])))
        allrows.extend(dict(id=j,**v) for v in rings)
        tests.extend(dict(id=j,**v) for v in checks)
    save(out/'rings.csv',allrows)
    save(out/'checks.csv',tests)
    save(out/'direct.csv',compare)
    for w in (0.,W):
        for contrast in (.1,.2,.3):
            g = [r for r in compare if r['omega']==w and r['contrast']==contrast]
            assert len(g)==32
            med = {k:np.median([r[k] for r in g]) for k in
                   ('shift','before','after','retained','density_before','density_after')}
            summary.append(dict(omega=w,contrast=contrast,**med,max_error=max(r['interpolation_error'] for r in g),
                                smaller=sum(r['after']<r['before'] for r in g),
                                better_density=sum(r['density_after']<r['density_before'] for r in g)))
    save(out/'summary.csv',summary)
    print('Direct integrations',len(compare))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
