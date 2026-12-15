"""Test quadrupolar flows before beam mixing on the frozen NGC 1744 rings."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from ngc1744_harmonics import (save, velocities, gas_pair, beam_weights, covariance,
                              RADII, KPC_PER_ARCSEC, empirical_rar)


def speed(points, planes, report):
    v, _, g = velocities(points, planes, 'resolved', report, with_baryons=True)
    r = np.linalg.norm(points, axis=1)
    ok = (r>0) & (g>0) & np.isfinite(g)
    s = np.full_like(r, np.nan)
    s[ok] = (np.sin(np.deg2rad(62))*points[ok,0]/r[ok]
             *np.sqrt(empirical_rar(g[ok])*r[ok]*KPC_PER_ARCSEC*3.085677581491367e19)/1000)
    return np.stack([v['qumond'],v['nfw'],s],axis=1)


def response(points, r):
    phi = np.arctan2(points[:,1],points[:,0])
    x,y = np.cos(phi),np.sin(phi)
    c,s = np.cos(2*phi),np.sin(2*phi)
    los = np.column_stack((x*c-y*s,x*s+y*c))
    np.testing.assert_allclose(los,np.stack((np.cos(3*phi),np.sin(3*phi)),1),atol=1e-14)
    radius = np.linalg.norm(points,axis=1)*KPC_PER_ARCSEC
    basis = np.stack([np.interp(radius,r,b) for b in np.eye(len(r))],axis=1)
    return np.sin(np.deg2rad(62))*(basis[:,:,None]*los[:,None,:]).reshape(len(points),-1)


def rms(x):
    return np.sqrt(np.sum(x*x)/12)


def main(sky,tracer,beam,old,out):
    out.mkdir()
    r = RADII[7:]
    assert len(r)==6
    phi = np.arange(64)*np.pi/32
    t = (r[:,None,None]/KPC_PER_ARCSEC*np.stack((np.cos(phi),np.sin(phi)),1)).reshape(-1,2)
    F = np.stack([np.cos(phi),np.cos(3*phi),np.sin(3*phi)])/32
    def fit(v):
        assert np.isfinite(v).all()
        return F@v.reshape(6,64,-1)
    beams = {m['configuration']:covariance(m) for m in json.loads(beam.read_text())['maps']}
    with np.load(tracer) as x:
        p = np.column_stack((x['major_arcsec'],x['minor_arcsec']))
        flux = x['hi_msun']
    W,valid = beam_weights(p,flux,t,beams['r10_t00']-beams['r00_t00'])
    assert valid.all()
    used = np.unique(W.indices[W.data>0])
    W = W[:,used]
    p = p[used]
    np.testing.assert_allclose(W@np.ones(len(p)),1.,atol=1e-12)
    direct = fit(response(t,r))
    np.testing.assert_allclose(direct[:,1:].reshape(12,12),np.eye(12)*np.sin(np.deg2rad(62)),atol=1e-12)
    np.testing.assert_allclose(direct[:,0],0,atol=1e-12)
    B = fit(W@response(p,r))
    A = B[:,1:].reshape(12,12)
    print('condition',np.linalg.cond(A))
    assert np.linalg.cond(A)<100
    with old.open() as f:
        frozen = {(v['setting'],v['law'],int(v['index'])):[float(v[k]) for k in ('C1','C3','S3')]
                  for v in csv.DictReader(f)}
    assert len(frozen)==432
    X = np.column_stack((np.ones(6),r-r.mean()))
    rows,knots = [],[]
    for label in sorted({k[0] for k in frozen}):
        folder,case = label.rsplit('_',1)
        root = sky/folder/case
        report = json.loads((root/'fields/report.json').read_text())
        gas_pair(root/'source/sources.json',tracer,report)
        with np.load(root/'fields/planes.npz') as planes:
            raw = fit(speed(t,planes,report))
            beamfit = fit(W@speed(p,planes,report))
        for j,law in enumerate(('qumond','nfw','empirical')):
            np.testing.assert_allclose(beamfit[:,:,j],[frozen[label,law,i] for i in range(7,13)],
                                       rtol=0,atol=1e-10)
            if not j:
                continue
            q,h = beamfit[:,:,0],beamfit[:,:,j]
            gap = (q-h)[:,1:]
            original = (raw[:,:,0]-raw[:,:,j])[:,1:]
            scaled = h*np.exp(X@np.linalg.lstsq(X,np.log(q[:,0]/h[:,0]),rcond=None)[0])[:,None]
            delta = (q-scaled)[:,1:].ravel()
            row = dict(setting=label,law=law,direct=rms(original),beam=rms(gap),
                       transfer_change=rms(gap-original),scaled=rms(delta))
            for n,kind in [(1,'constant'),(2,'linear'),(6,'free')]:
                L = np.kron(X[:,:n] if n<6 else np.eye(6),np.eye(2))
                M = A@L
                w = L@np.linalg.lstsq(M,delta,rcond=None)[0]
                resid = delta-A@w
                row[kind] = rms(resid)
                row[kind+'_peak'] = np.linalg.norm(w.reshape(6,2),axis=1).max()
                row[kind+'_leak'] = rms(B[:,0]@w)
                if n<6:
                    cv = np.empty(12)
                    for k in range(6):
                        mask = np.arange(12)//2!=k
                        b,_,rank,_ = np.linalg.lstsq(M[mask],delta[mask],rcond=None)
                        assert rank==2*n
                        cv[~mask] = delta[~mask]-M[~mask]@b
                    row[kind+'_held'] = rms(cv)
                else:
                    assert rms(resid)<1e-11
                for i,(a,b) in enumerate(w.reshape(6,2)):
                    knots.append(dict(setting=label,law=law,mode=kind,kpc=r[i],a=a,b=b))
            rows.append(row)
    assert len(rows)==48
    save(out/'gaps.csv',rows)
    save(out/'flows.csv',knots)
    for law in ('nfw','empirical'):
        for k in list(rows[0])[2:]:
            print(law,k,np.percentile([v[k] for v in rows if v['law']==law],[0,50,100]))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
