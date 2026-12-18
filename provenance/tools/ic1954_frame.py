"""Feasibility of opposing baryon acceleration matches in one translating frame."""
import csv
import sys
import json
from pathlib import Path
from itertools import combinations
import numpy as np
from scipy.optimize import linprog

theta=np.arange(-4,5)*np.pi/32
u=np.column_stack([np.cos(theta),np.sin(theta)])
def rows(name):
    with open(name) as f:
        yield from csv.DictReader(f)

def key(row):
    return (row['origin'],row['geometry'],int(row['mesh']),float(row['box_kpc']),float(row['co_factor']))

full=sys.argv[1]=='full'
fields={}
centres={}
for f in ['prior.csv']+(['fine.csv'] if full else []):
    for row in rows(f):
        if row['model']!='newton':
            continue
        k=key(row)
        i,j=(int(row['radius_arcsec'])-40)//16,int(row['pair'])-1
        side=int(row['side']=='-')
        centre=np.array([float(row['centre_'+a+'_ms2']) for a in 'xy'])*1e12
        np.testing.assert_array_equal(centres.setdefault(k,centre),centre)
        raw=float(row['raw_inward_ms2'])*1e12
        rel=float(row['relative_inward_ms2'])*1e12
        np.testing.assert_allclose(raw+(-1)**side*u[j]@centre,rel,atol=1e-10,rtol=1e-12)
        v=fields.setdefault(k,np.full((5,9,2),np.nan))
        if np.isfinite(v[i,j,side]):
            np.testing.assert_allclose(v[i,j,side],raw,atol=1e-9,rtol=1e-10)
        v[i,j,side]=raw
assert len(fields)==(28 if full else 12)
if full:
    for row in rows('rays.csv'):
        if row['model']!='newton' or int(row['radius_arcsec'])>104 or not 1<=int(row['pair'])<=9:
            continue
        assert int(row['covered'])==1
        k=key(row)
        i,j=(int(row['radius_arcsec'])-40)//16,int(row['pair'])-1
        v=fields[k]
        raw=np.array([float(row[a+'_ms2']) for a in ('plus','minus')])*1e12-(u[j]@centres[k])*np.array([1,-1])
        if i%2==0:
            np.testing.assert_allclose(v[i,j],raw,atol=1e-10)
        else:
            assert np.isnan(v[i,j]).all()
            v[i,j]=raw

def matches(m,d,dex):
    # Each direction supplies a strip. The most populated intersection
    # contains a vertex unless it uses only one direction.
    t=np.tanh(np.log(10)*dex/2)
    low=(-d-t*m).max(axis=(0,1))
    high=(-d+t*m).min(axis=(0,1))
    viable=np.flatnonzero((low<=high)&(m.min(axis=(0,1))>0))
    candidates=[np.zeros(2)]
    candidates.extend(u[i]*(low[i]+high[i])/2 for i in viable)
    for i,j in combinations(viable,2):
        for a in (low[i],high[i]):
            for b in (low[j],high[j]):
                candidates.append(np.linalg.solve(u[[i,j]],[a,b]))
    c=np.stack(candidates)
    valid=(abs(d[None]+(c@u.T)[:,None,None,:])<=t*m+1e-10).all((1,2))&(m.min((0,1))>0)
    best=valid.sum(1).argmax()
    return dict(individually=len(viable),zero=int(valid[0].sum()),common=int(valid[best].sum()),
                example_xy=c[best].tolist(),example_angles=np.rad2deg(theta[valid[best]]).tolist())

def fit(a,c):
    assert np.isfinite(a).all()
    m=a.mean(-1)
    d=(a[...,0]-a[...,1])/2
    out=dict(nonpositive_mean=int((m<=0).sum()),raw_outward=int((a<=0).sum()),
             relative_outward=int(((a+((c@u.T)[:,None,:,None]*[1,-1]))<=0).sum()))
    for dex in (.03,.05):
        out[str(dex)]=matches(m,d,dex)
        out[str(dex)]['sampled']=int(((abs(d+(c@u.T)[:,None,:])<=np.tanh(np.log(10)*dex/2)*m)&(m>0)).all((0,1)).sum())
    if m.min()>0:
        A=np.broadcast_to(u,(*m.shape,2)).reshape(-1,2)
        B=np.vstack((A,-A))
        b=np.r_[-d.ravel(),d.ravel()]
        res=linprog([0,0,1],A_ub=np.column_stack((B,-np.tile(m.ravel(),2))),b_ub=b,
                    bounds=[(None,None),(None,None),(0,None)])
        assert res.success
        t=np.max(abs(d+u@res.x[:2])/m)
        np.testing.assert_allclose(t,res.fun,atol=1e-8)
        out['minimax_dex']=float(2*np.arctanh(t)/np.log(10)) if t<1 else None
        for dex in (.03,.05):
            assert (out[str(dex)]['common']==9)==(t<=np.tanh(np.log(10)*dex/2))
    return out

result={}
for geom in sorted({k[:2] for k in fields}):
    group=[k for k in fields if k[:2]==geom]
    for scope in (['nominal','fine3','fine5'] if full else ['nominal']):
        selected=[k for k in group if (k[4]==1 if scope=='nominal' else k[2]==768)]
        assert len(selected)==(3 if scope=='nominal' else 6)
        result['_'.join((*geom,scope))]=fit(np.stack([fields[k] for k in selected])[:,::1 if scope=='fine5' else 2],
                                             np.stack([centres[k] for k in selected]))
print(json.dumps(result,indent=2,allow_nan=False))
