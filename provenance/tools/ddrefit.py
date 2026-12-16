"""Perturb both flux and moment, then refit the seven pilot rings."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from astropy.io import fits
from ddo154_cube_noise import inspect
from ddo154_ring_noise import footprint, fit, covariance, project
from ddo154_response import library
from ddo154_noise_direction import margins


def unpack(t):
    a = np.zeros(t.shape[:-1]+(8,8))
    a[...,0,:] = t[...,:8]
    a[...,:,0] = t[...,:8]
    i = np.arange(1,8)
    a[...,i,i] = t[...,8:15]
    return a,t[...,15:]


def solve(t):
    a,b = unpack(t)
    assert np.all(np.linalg.eigvalsh(a)[...,0]>0)
    return np.linalg.solve(a,b[...,None])[...,0]


def draws(folder):
    info = inspect(folder)
    mask,rings,axis = footprint(folder)
    x = np.column_stack([np.ones(len(axis)),axis[:,None]*(rings[:,None]==np.arange(7))])
    op = np.column_stack([x,x[:,1:]**2])
    planes = []
    for f in info['files']:
        with fits.open(folder/f['file'],memmap=True) as hdul:
            planes.append(np.stack([p[mask] for p in hdul[0].data[0]]).astype(float))
    grid = np.array(info['velocity_kms'])-375
    widths = -np.diff(info['edges_kms'])
    rng = np.random.default_rng(1762603)
    for half in (65,80):
        ids = abs(grid)<=half
        v,dv = grid[ids],widths[ids]
        def response(p):
            return np.concatenate([(p@op)[:,None,:]*dv[None,:,None],
                                  (p@x)[:,None,:]*(dv*v)[None,:,None]],axis=2)
        base = np.stack([response(p[ids]).diagonal(axis1=0,axis2=1).sum(-1) for p in planes])
        beta = solve(base)
        fits0 = [fit(p[ids],v,dv,rings,axis) for p in planes]
        np.testing.assert_allclose(beta,[s[0] for s in fits0],atol=1e-9)
        a,_ = unpack(base)
        for side,sign in [('low',-1),('high',1)]:
            k = (sign*grid>=90)&(sign*grid<=115)
            assert k.sum()>=7 and not (k&ids).any()
            r = np.concatenate([response(p[k]) for p in planes],axis=-1)
            linear = np.concatenate([project(p[k],f,v,dv) for p,f in zip(planes,fits0)],axis=-1)
            for block in (1,3,5):
                cov = covariance(r,block)
                d,u = np.linalg.eigh(cov)
                assert d[0]>-1e-10*d[-1]
                noise = ((rng.normal(size=(8192,len(d)))*np.sqrt(d.clip(0)))@u.T).reshape(-1,2,23)
                full = solve(base+noise)
                da,db = unpack(noise)
                delta = np.linalg.solve(a,(db-(da@beta[...,None])[...,0])[...,None])[...,0]
                assert np.all(full[...,1:]*beta[:,1:]>0)
                lin = (delta[...,1:]*np.sign(beta[:,1:])).reshape(len(noise),14)
                sd = np.sqrt(covariance(linear,block).diagonal())
                np.testing.assert_allclose(lin.std(0),sd,rtol=.06)
                yield (half,side,block),abs(beta[:,1:]),abs(full[...,1:]),lin.reshape(-1,2,7)


def main(folder):
    models,w,va = library(4040*np.pi/648000,np.loadtxt('iorio.txt'))
    obs = json.loads(Path('profile.json').read_text())['observations']['circular']
    c = np.array(obs['cov_dex2']['diagonal'])
    p = va[2:9]**2
    t = np.linalg.solve(np.linalg.cholesky(w@c@w.T),w)
    rows = []
    changes = []
    for key,v,sim,lin in draws(folder):
        bends = (np.log10(sim**2+p)-np.log10(v**2+p))@w.T
        approx = (lin*2*v/(v**2+p)/np.log(10))@w.T
        for tag,true,first in [('speed',sim-v,lin),('bend',bends,approx)]:
            for name,a,b in [('NA',true[:,0],first[:,0]),('R',true[:,1],first[:,1]),
                             ('R-NA',true[:,1]-true[:,0],first[:,1]-first[:,0])]:
                sd = a.std(0)
                rows.append([*key,tag,name,sd.min(),sd.max(),
                             max(abs(a.mean(0))/sd),max(np.sqrt(((a-b)**2).mean(0))/sd)])
        probs = []
        for setting,m in models.items():
            q = m['qumond'][2:9]
            for anchor in ('sparc_m_l_0p5','zhang_photometry'):
                n = m[anchor][2:9]
                ref,_ = margins(v,p,q,n,c,w)
                central = np.array([ref['natural'],ref['robust']])
                gap = t@np.log10(q/n)
                def dist(z):
                    return np.sum(((np.log10(sim**2+p)-np.log10(z))@t.T)**2,axis=-1)
                score = dist(n)-dist(q)
                np.testing.assert_allclose(score,central+2*(bends@np.linalg.solve(
                    np.linalg.cholesky(w@c@w.T).T,gap)),atol=1e-8)
                flip = (score*central<0).mean(0)
                diff = (score[:,0]*score[:,1]<0).mean()
                changes.append([*key,*setting,anchor,*central,*flip,diff])
                probs.append([*flip,diff])
        print(key,'flip NA/R and disagreement min/max',np.min(probs,0),np.max(probs,0))
    for stat in ('speed','bend'):
        for image in ('NA','R','R-NA'):
            z = np.array([r[5:] for r in rows if r[3:5]==[stat,image]])
            print(stat,image,'min_sd max_sd max_bias max_linear',z[:,0].min(),z[:,1:].max(0))
    for file,header,data in [
        ('summary','half side block stat image min_sd max_sd max_abs_bias_sd max_linear_error_sd',rows),
        ('changes','half side block height box mesh anchor NA R flip_NA flip_R disagreement',changes)]:
        with open(file+'.csv','w') as f:
            out = csv.writer(f,lineterminator='\n')
            out.writerow(header.split())
            out.writerows(data)


if __name__=='__main__':
    main(Path(sys.argv[1]))
