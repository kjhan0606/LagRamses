"""Blind angular contrasts of opposing-ray means. Units of 1e-12 m/s^2."""
import sys
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

meta=json.loads(Path('report.json').read_text())
theta=np.deg2rad(meta['shared_azimuth_deg'])
np.testing.assert_allclose(theta,np.arange(-4,5)*np.pi/32)
fields={}
with open('radial_samples.csv') as f:
    for row in csv.DictReader(f):
        i=int(row['radius_arcsec'])
        j=int(row['pair'])
        if i>104 or not 1<=j<=9:
            continue
        assert int(row['covered'])==1 and i in range(40,105,16)
        k=(row['origin'],row['geometry'],int(row['mesh']),float(row['co_factor']),row['model'])
        a=fields.setdefault(k,np.full((5,9),np.nan))
        assert np.isnan(a[(i-40)//16,j-1])
        a[(i-40)//16,j-1]=(float(row['plus_ms2'])+float(row['minus_ms2']))*5.e11
assert len(fields)==40 and all(np.isfinite(v).all() for v in fields.values())
geoms=sorted({k[:2] for k in fields})
assert len(geoms)==4

def separate(q,n):
    # Find nearest points in two convex hulls. Project all actual pairs on
    # the joining unit vector to obtain a lower bound on the same margin.
    m=len(q)
    assert q.shape==n.shape
    A=np.vstack([q,-n])
    scale=np.linalg.norm(A,axis=1).max()
    gram=(A/scale)@(A/scale).T
    mat=np.repeat(np.eye(2),m,axis=1)
    fit=minimize(lambda x:.5*x@gram@x,np.full(2*m,1/m),jac=lambda x:gram@x,
        bounds=[(0,1)]*(2*m),method='SLSQP',options=dict(ftol=1e-14,maxiter=3000),
        constraints=dict(type='eq',fun=lambda x:mat@x-1,jac=lambda x:mat))
    assert fit.success,fit.message
    a,b=np.split(fit.x,2)
    v=(a/a.sum())@q-(b/b.sum())@n
    upper=np.linalg.norm(v)
    direction=v/upper if upper>1e-12 else np.zeros_like(v)
    lower=max(0.,(q@direction).min()-(n@direction).max())
    assert upper-lower < 1.e-4, (lower,upper)
    return direction,lower,upper

out=[]
weights={}
fine=sys.argv[1:]==['fine']
stream=fine or sys.argv[1:]==['stream']
if fine:
    trial={}
    with open('fine.csv') as f:
        for row in csv.DictReader(f):
            i,j=int(row['radius_arcsec']),int(row['pair'])
            if i>104 or not 1<=j<=9:
                continue
            assert int(row['mesh'])==768 and int(row['covered'])==1 and i in range(40,105,16)
            k=(row['origin'],row['geometry'],float(row['box_kpc']),float(row['co_factor']),row['model'])
            a=trial.setdefault(k,np.full((5,9),np.nan))
            assert np.isnan(a[(i-40)//16,j-1])
            a[(i-40)//16,j-1]=(float(row['plus_ms2'])+float(row['minus_ms2']))*5.e11
    assert len(trial)==48 and all(np.isfinite(a).all() for a in trial.values())
    bounds=[]
# For in-plane m=0,2 motions, divide v_los by sin(i) cos(theta).
# Tangential and radial components enter as f and tan(theta)*f.
harm=np.column_stack([np.ones_like(theta),np.cos(2*theta),np.sin(2*theta)])
los=np.column_stack([harm,np.tan(theta)[:,None]*harm])
square=(los[:,:,None]*los[:,None,:]).reshape(len(theta),-1)
for label in (('linear','square') if stream else ('m0','m02')):
    B=np.ones((9,1))
    if label=='m02':
        B=harm
    if stream:
        basis=los if label=='linear' else square
        left,s,_=np.linalg.svd(basis,full_matrices=False)
        B=left[:,s>s[0]*1e-12]
        assert B.shape[1]==(4 if label=='linear' else 7),s
    u=np.linalg.qr(B,mode='complete')[0][:,B.shape[1]:]
    P=u@u.T
    np.testing.assert_allclose(P@B,0,atol=1e-13)
    if stream:
        np.testing.assert_allclose(P@basis,0,atol=1e-12)
    for ix in ([0,2,4],[0,1,2,3,4]):
        def bank(mesh,co):
            def project(model):
                return np.stack([(fields[(*g,mesh,c,model)][ix]@P).ravel() for g in geoms for c in co])
            return project('qumond'),project('newton')
        qc,nc=bank(256,[1.])
        q,n=bank(512,[1.])
        qa,na=bank(512,[.5,1.,2.])
        if fine:
            def project_trial(model,boxes):
                return np.stack([(trial[(*g,b,c,model)][ix]@P).ravel()
                                 for g in geoms for b in boxes for c in (.5,1.,2.)])
            w,lo,hi=separate(qa,na)
            assert lo>0
            w=(w.reshape(len(ix),9)@P).ravel()
            w/=np.linalg.norm(w)
            np.testing.assert_allclose(w.reshape(len(ix),9)@basis,0,atol=1e-10)
            weights[f'{len(ix)}_{label}']=w.reshape(len(ix),9).tolist()
            for boxes in ([64],[96],[64,96]):
                tq,tn=(project_trial(m,boxes) for m in ('qumond','newton'))
                for joint in (False,True):
                    a,b=(np.vstack((qa,tq)),np.vstack((na,tn))) if joint else (tq,tn)
                    _,l,h=separate(a,b)
                    margin=(a@w).min()-(b@w).max()
                    assert margin<=h+1e-8
                    bounds.append(dict(radii=len(ix),remove=label,boxes='+'.join(map(str,boxes)),
                        include512=int(joint),train512=lo,frozen=margin,refit_lower=l,refit_upper=h))
            continue
        both_q,both_n=np.vstack((qc,qa)),np.vstack((nc,na))
        v,lo,hi=separate(both_q,both_n) if stream or sys.argv[1:]==['joint'] else separate(qc,nc)
        key=f'{len(ix)}_{label}'
        if stream:
            # Reproject before normalizing near coincident hulls. A direction
            # is usable only when it certifies a strictly positive lower bound.
            v=(v.reshape(len(ix),9)@P).ravel()
            if np.linalg.norm(v)>0:
                v/=np.linalg.norm(v)
            lo=max(0.,(both_q@v).min()-(both_n@v).max())
            assert -1e-10 < hi-lo < 1e-4
            if lo==0:
                v.fill(0.)
            np.testing.assert_allclose(v.reshape(len(ix),9)@basis,0,atol=1e-8)
        weights[key]=v.reshape(len(ix),9).tolist()
        np.testing.assert_allclose(v.reshape(len(ix),9)@B,0,atol=1.e-8)
        for scope,co in [('nominal',[1.]),('molecular',[.5,1.,2.]),('include_zero',[0.,.5,1.,2.])]:
            qf,nf=bank(512,co)
            w,lower,upper=separate(qf,nf)
            margin=(qf@v).min()-(nf@v).max()
            assert margin<=upper+1e-7
            out.append(dict(radii=len(ix),remove=key.split('_')[1],scope=scope,
                     train_lower=lo,train_upper=hi,transfer=margin,refit_lower=lower,
                     refit_upper=upper,nominal_mesh_shift=np.max(abs((q-qc)@v))+np.max(abs((n-nc)@v)),
                     same_source_min=np.min(np.linalg.norm(qf-nf,axis=1))))
if fine:
    out=bounds
with open('margins.tsv','x') as f:
    writer=csv.DictWriter(f,fieldnames=out[0].keys(),delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(out)
print(json.dumps(dict(weights=weights,geometries=geoms,angles_deg=meta['shared_azimuth_deg']),
                 allow_nan=False,indent=2))
