"""Exact three-ring first-harmonic perturbation needed to erase a bend residual."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from ddo168_moments import read,write_table,fit,pressure,R,W
from ddo168_components import classify


def shift(v,dp,sini,target,central):
    def b(d):
        a = (v+d/sini)**2+dp
        assert min(a)>0
        return W@np.log10(a/R)
    direction = np.sign(target-b(0))*np.sign(W)
    if central:
        direction[[0,2]] = 0
    # On the positive-speed branch each term changes monotonically in its own speed.
    limit = .999*np.min((v-np.sqrt(np.maximum(-dp,0)))*sini)
    assert limit>0
    ans = brentq(lambda h:b(h*direction)-target,0,limit)
    assert abs(b(ans*direction)-target)<1e-10
    return ans


base,out = map(Path,sys.argv[1:])
out.mkdir()
z = np.load(base/'ddo168_components_1756387/products/fits.npz')
rows = read(base/'ddo168_projected_1756468/products/cases.csv')
P = z['params']
pair = P[:,:,3:9].reshape(2,-1,2,3)
pair = np.take_along_axis(pair,pair[:,:,:,1].argsort(2)[...,None],axis=2)
diff = np.max(abs(pair[0,:,:,1]-pair[1,:,:,1]),axis=1)
area = pair[:,:,:,0]*pair[:,:,:,2]
choice = (area/np.maximum(area.sum(2,keepdims=True),1e-30)).mean(0).argmax(1)
records = []
for a,b in zip(rows[::2],rows[1::2],strict=True):
    key = {k:a[k] for k in ('inc','map','cells','cut','tol','h','support')}
    assert all(b[k]==v for k,v in key.items()) and a['model']=='q' and b['model']=='nfw'
    inc = float(a['inc'])
    y = z['y']/np.cos(np.deg2rad(inc))
    r,t = np.hypot(z['x'],y),np.arctan2(y,z['x'])
    m = [classify(p,int(a['cut'])) for p in P]
    valid = m[0][0]&m[1][0]
    agree = m[0][2]&m[1][2]&(diff<float(a['tol']))
    k = int(a['map']=='R')
    parts = P[k,:,:3].copy()
    parts[agree] = pair[k,agree,choice[agree]]
    amp,c,s = parts.T
    I = valid*amp*s
    v,other,_,_ = fit(r,t,I,c,inc,.24,3)
    sel = valid if a['support']=='valid' else np.ones(len(I),bool)
    dp,_ = pressure(r[sel],I[sel],s[sel],float(a['h']))
    obs = W@np.log10((v**2+dp)/R)
    q,n = [float(d['mixed']) for d in (a,b)]
    rec = dict(**key,observed=obs,q=q,nfw=n,gap=q-n,other_mid=other[1])
    for d in (a,b):
        np.testing.assert_allclose(obs,float(d['obs']),rtol=0,atol=1e-11)
        for centre in (False,True):
            label = d['model']+('_middle' if centre else '_all')
            rec[label] = shift(v,dp,np.sin(np.deg2rad(inc)),float(d['mixed']),centre)
    records.append(rec)
summary = []
for inc in ('57.0','63.0','69.0'):
    group = [d for d in records if d['inc']==inc]
    assert len(group)==64
    entry = dict(inc=inc)
    for k in ('gap','q_all','nfw_all','q_middle','nfw_middle','other_mid'):
        entry[k+'_min'] = min(d[k] for d in group)
        entry[k+'_max'] = max(d[k] for d in group)
    summary.append(entry)
write_table(out/'summary.csv',summary)
write_table(out/'cases.csv',records)
