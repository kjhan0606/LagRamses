"""Require both velocity centroids to match before selecting a common component."""
import sys
from pathlib import Path
import numpy as np
from ddo168_mixture import read,write_table,fit,pressure,classify,R,W

base,out = map(Path,sys.argv[1:])
out.mkdir()
z = np.load(base/'ddo168_components_1756387/products/fits.npz')
ref = read(base/'ddo168_moments_1756264/products/summary.csv')
prior = read(base/'ddo168_mixture_1756414/products/cases.csv')
P = z['params']
pair = P[:,:,3:9].reshape(2,-1,2,3)
pair = np.take_along_axis(pair,pair[:,:,:,1].argsort(2)[...,None],axis=2)
diff = np.max(abs(pair[0,:,:,1]-pair[1,:,:,1]),axis=1)
rows,counts = [],[]
for cut in (10,25):
    m = [classify(p,cut) for p in P]
    common = m[0][0]&m[1][0]
    split = m[0][2]&m[1][2]
    score = pair[:,:,:,0]*pair[:,:,:,2]
    score /= np.maximum(score.sum(2,keepdims=True),1e-30)
    choice = score.mean(0).argmax(1)
    for tol in (3,6):
        agree = split&(diff<tol)
        counts.append(dict(cut=cut,tolerance=tol,both=split.sum(),agree=agree.sum(),
                           same_dominant=sum(agree&(score[0].argmax(1)==score[1].argmax(1)))))
        for name,p,parts in zip(('NA','R'),P,pair):
            for inc in (57.,63.,69.):
                d = next(a for a in ref if a['map']==name and float(a['inc'])==inc)
                y = z['y']/np.cos(np.deg2rad(inc))
                r,t = np.hypot(z['x'],y),np.arctan2(y,z['x'])
                for mode in ('single','shared'):
                    a = p[:,:3].copy()
                    if mode=='shared':
                        a[agree] = parts[agree,choice[agree]]
                    hgt,c,s = a.T
                    I = np.where(common,hgt*s,0.)
                    rot,_,cov,cond = fit(r,t,I,c,inc,.24,3)
                    assert max(cond)<6
                    for h in (.25,.4):
                        for support in ('zero','valid'):
                            use = common if support=='valid' else np.ones(len(r),bool)
                            dp,_ = pressure(r[use],I[use],s[use],h)
                            assert min(rot**2+dp)>0
                            b = W@np.log10((rot**2+dp)/R)
                            if support=='zero' and mode=='single':
                                prev, = [u for u in prior if u['map']==name and float(u['inc'])==inc
                                         and int(u['cut'])==cut and float(u['h'])==h and u['mode']==mode
                                         and u['phase']=='-1']
                                np.testing.assert_allclose(b,float(prev['bend']),atol=1e-12,rtol=0)
                            rows.append(dict(inc=inc,map=name,cut=cut,tolerance=tol,mode=mode,h=h,
                                             support=support,bend=b,raw=W@np.log10(rot**2/R),
                                             coverage=min(cov),q_res=b-float(d['q']),halo_res=b-float(d['halo'])))
assert len(rows)==192
summary = []
for inc in (57.,63.,69.):
    for mode in ('single','shared'):
        for support in ('zero','valid'):
            g = [d for d in rows if d['inc']==inc and d['mode']==mode and d['support']==support]
            summary.append(dict(inc=inc,mode=mode,support=support,minimum=min(d['bend'] for d in g),
                                maximum=max(d['bend'] for d in g),coverage=min(d['coverage'] for d in g),
                                min_res=min(min(d['q_res'],d['halo_res']) for d in g)))
write_table(out/'summary.csv',summary)
write_table(out/'counts.csv',counts)
write_table(out/'cases.csv',rows)
