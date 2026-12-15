"""Full-speed distance to declining spherical shells with uncertain covariance."""
import csv
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np
from scipy.optimize import nnls
from scipy.special import ndtr,ndtri
from ddo133_baryon_inputs import TABLE_SHA256,sha256,write_csv


def errors(path):
    assert sha256(path)==TABLE_SHA256
    with ZipFile(path) as z,z.open('finalrot/ddo133_onlinetab.txt') as f:
        header=[next(f).decode().split() for _ in range(5)][-1]
        assert header[1]=='R["]' and header[8]=='err_Vc'
        r,s=np.loadtxt(f,usecols=(0,7),unpack=True)
    np.testing.assert_array_equal(r,np.arange(11,166,11))
    assert np.all(np.isfinite(s[-10:])&(s[-10:]>0))
    return r[-10:],s[-10:]


def nearest(r,b,v,initial,cov):
    # Columns add a uniform sphere truncated at each ring. Radius units
    # rescale the density coordinates without changing the feasible speeds.
    A=np.minimum.outer(r**3,r**3)/r[:,None]
    A/=A.max(axis=0)
    D=np.linalg.inv(A)
    W=np.linalg.inv(np.linalg.cholesky(cov))
    P=W.T@W
    assert np.all(D@(initial**2-b)>-1e-7)
    if max(abs(initial-v))<1e-9:
        return 0.,0.,v
    x=initial
    best=np.linalg.norm(W@(x-v))
    fit=x
    lower=0.
    for _ in range(40):
        J=A/(2*x[:,None])
        z=nnls(W@J,W@(v-x+(x*x-b)/(2*x)),maxiter=300)[0]
        x=np.sqrt(b+A@z)
        assert np.isfinite(x).all()
        d=np.linalg.norm(W@(x-v))
        if d<best:
            best,fit=d,x
        # L = (u-v)'P(u-v) - lambda'D(u^2-b). Nonnegative
        # multipliers and positive curvature bound every feasible u.
        lam=np.maximum(0,A.T@(P@(x-v)/x))
        for factor in (1.,.8,.5,.25,.1):
            h=D.T@(factor*lam)
            H=P-np.diag(h)
            if np.linalg.eigvalsh(H)[0]<=1e-10:
                continue
            residual=P@(x-v)-h*x
            dual=d*d-h@(x*x-b)-residual@np.linalg.solve(H,residual)
            lower=max(lower,np.sqrt(max(0,dual-1e-12)))
            break
        if best-lower<1e-7:
            break
    assert lower<=best+1e-8 and min(D@(fit**2-b))>=-1e-7
    return lower,best,fit


def main(base,archive,out):
    r,s=errors(archive)
    from ddo133_shellbound import inputs,solve,R,RADII,M_PER_KPC
    use=R>1
    np.testing.assert_array_equal(RADII[use],r)
    groups={}
    with (base/'ddo133_shellbound_1754588/products/bounds.csv').open() as f:
        for a in csv.DictReader(f):
            if a['condition']=='decreasing' and a['group']=='broad' and a['view']=='-1':
                groups[tuple(a[k] for k in keys)]=float(a["speed"])
    assert len(groups)==144
    rows=[]
    profiles=[]
    for info,g,q in inputs(base):
        if info['view']!=-1:
            continue
        key=tuple(str(info[k]) for k in keys)
        b=g[use]*R[use]*M_PER_KPC/1e6
        v=np.sqrt(q[use]*R[use]*M_PER_KPC/1e6)
        gap,x,_=solve(R[use],b,v,True)
        np.testing.assert_allclose(gap,groups.pop(key),atol=1e-9)
        for rho in (0.,.5,.9):
            cov=np.outer(s,s)*rho**np.abs(np.subtract.outer(np.arange(10),np.arange(10)))
            lo,hi,fit=nearest(r,b,v,x,cov)
            meta=dict(zip(keys,key),rho=rho)
            rows.append(dict(**meta,lower=lo,upper=hi,p_upper=ndtr(hi/2),
                             scale90_upper=hi/(2*ndtri(.9))))
            for radius,y,z in zip(r,v,fit):
                profiles.append(dict(**meta,radius=radius,qumond=y,halo=z))
    assert not groups and len(rows)==432
    out.mkdir()
    write_csv(out/'errors.csv',[dict(radius=a,sigma=b) for a,b in zip(r,s)])
    write_csv(out/'bounds.csv',rows)
    write_csv(out/'profiles.csv',profiles)
    print('max gap',max(a['upper']-a['lower'] for a in rows))
    for centre in ('iorio','p3'):
        for rho in (0.,.5,.9):
            part=[a for a in rows if a['origin']==centre and a['mesh']=='fine' and a['rho']==rho]
            assert len(part)==24
            print(centre,rho,sum(a['upper']==0 for a in part),
                  min(a['p_upper'] for a in part),max(a['p_upper'] for a in part),
                  max(a['scale90_upper'] for a in part))


keys='origin ml gas light mesh pa'.split()
if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
