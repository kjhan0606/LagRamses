"""Forecast information left after an arbitrary log-speed offset and linear slope."""
import sys
from pathlib import Path
import numpy as np
from rar_relative_angle import read,write_table

base,out = map(Path,sys.argv[1:])
out.mkdir()
rows = []
for i in range(6):
    parent = base/f'ddo47_outer_1756508_{i}/products'
    data = read(parent/'rings.csv')
    for ref in read(parent/'summary.csv'):
        key = {k:ref[k] for k in ('inc','map','ml','cells')}
        d = [t for t in data if all(t[k]==v for k,v in key.items())]
        assert [int(t['arcsec']) for t in d]==list(range(120,211,15))
        if ref['window']=='buffer':
            d = d[2:]
        x = np.array([float(t['r']) for t in d])
        V = np.array([[float(t[k]) for t in d] for k in ('vq','vhalo')])*np.sin(np.deg2rad(float(key['inc'])))
        z = np.log(V[0]/V[1])
        w = np.zeros(len(x))
        w[[0,len(x)//2,-1]] = [-.5,1.,-.5]
        np.testing.assert_allclose(2*w@z/np.log(10),float(ref['gap']),atol=1e-12,rtol=0)
        X = np.column_stack([np.ones(len(x)),x-x.mean()])
        L = np.diff(np.eye(len(x)),n=2,axis=0)
        np.testing.assert_allclose(L@X,0,atol=1e-12)
        for rho in (0.,.5,.9):
            corr = rho**abs(np.subtract.outer(np.arange(len(x)),np.arange(len(x))))
            for tag,v in zip(('q','halo'),V):
                cov = corr/np.outer(v,v)
                def norm(a,C):
                    return np.sqrt(a@np.linalg.solve(C,a))
                triplet = abs(w@z)/np.sqrt(w@cov@w)
                if rho==0:
                    np.testing.assert_allclose(triplet,abs(float(ref['gap']))/float(ref['sigma_'+tag[0]]),atol=1e-11)
                beta = np.linalg.solve(X.T@np.linalg.solve(cov,X),X.T@np.linalg.solve(cov,z))
                shape = norm(z-X@beta,cov)
                np.testing.assert_allclose(shape,norm(L@z,L@cov@L.T),atol=1e-11)
                assert triplet<=shape+1e-10
                rows.append(dict(**key,window=ref['window'],rho=rho,reference=tag,
                                 beam_ratio=float(ref['spacing'])/float(ref['beam']),
                                 gap=float(ref['gap']),triplet=triplet,shape=shape,
                                 full=norm(V[0]-V[1],corr)))
assert len(rows)==288
summary = []
for win in ('outer','buffer'):
    for inc in ('30.0','37.4','55.0'):
        for rho in (0.,.5,.9):
            group = [d for d in rows if d['inc']==inc and d['window']==win and d['rho']==rho]
            assert len(group)==16
            a = dict(window=win,inc=inc,rho=rho,spacing_over_beam=group[0]['beam_ratio'])
            for k in ('gap','triplet','shape','full'):
                a[k+'_min'] = min(d[k] for d in group)
                a[k+'_max'] = max(d[k] for d in group)
            summary.append(a)
write_table(out/'summary.csv',summary)
write_table(out/'cases.csv',rows)
