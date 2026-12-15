"""Grid transfer of signed DDO 133 bends and the cost of retaining every bend."""
import csv
from pathlib import Path
import sys
import numpy as np
from ddo133_joint import R, RADII, bends, label, family, GROUPS, selection, M_PER_KPC
from ddo133_mass import radial, ring_grid, NATIVE, write_csv
from ddo133_shellbound import solve


def exact_shape(r,g,q):
    # Matching all chords leaves an affine difference in log acceleration.
    # Write total = s*q*10**(u*t), u in [0,1]. For fixed t every
    # nonnegative, declining shell condition is linear in s.
    u=np.log(r/r[0])/np.log(r[-1]/r[0])
    shell=np.diff(np.vstack([np.zeros(len(r)),np.diag(r*r)]),axis=0)
    shell/=np.diff(np.r_[0,r**3])[:,None]
    D=np.vstack([shell[:-1]-shell[1:],shell[-1]])
    W=D*q
    rhs=D@g
    def search(t,half):
        # Relax each inequality over an entire tilt bin. Since s>0,
        # maximizing its coefficient gives a superset of allowed s.
        A=10**((t+half)[:,None]*u)@np.maximum(W,0).T
        A+=10**((t-half)[:,None]*u)@np.minimum(W,0).T
        if half:
            A+=1e-12*np.abs(W).sum(1)
        ratio=np.divide(rhs,A,out=np.zeros_like(A),where=A!=0)
        lo=np.maximum(1.e-20,np.where(A>0,ratio,0.).max(1))
        hi=np.where(A<0,ratio,np.inf).min(1)
        ok=(lo<=hi)&~np.any((A==0)&(rhs>0),axis=1)
        s=np.clip(10**(-t/2),lo,np.maximum(lo,hi))
        loss=np.maximum(abs(np.log10(s)),abs(np.log10(s)+t))
        value=np.where(ok,loss,np.inf)
        k=np.argmin(value)
        return value[k],t[k],s[k]
    # |t|>2 already costs >1 dex. Bound the remaining domain by boxes.
    best=np.inf
    lower=np.inf
    for block in range(16):
        centers=-2.+(.5+np.arange(25000)+25000*block)*1e-5
        relaxed=search(centers,5e-6)[0]
        lower=min(lower,relaxed-5e-6)
        e,t,s=search(centers,0.)
        if e<best:
            best=e
            witness=s*q*10**(t*u)
    lower=max(0.,min(1.,lower))
    if not best<=1:
        return lower,None,None
    rho=shell@(witness-g)
    assert min(rho)>-1e-10 and max(np.diff(rho))<1e-10
    assert lower<=best+1e-10
    return lower,best,witness


def main(base,out):
    with (base/'ddo133_maprar_1754558/products/closest.csv').open() as f:
        frozen=[r for r in csv.DictReader(f) if r['view']=='0' and r['group']=='broad']
    assert len(frozen)==4
    with np.load(base/'ddo133_remap_1754481/products/fields.npz') as z:
        stars=float(z['stellar'])
    with np.load(base/'ddo133_mass_1753409_5/products/planes.npz') as z:
        grids={n:[z[f'extended_robust_{mesh}_{m}_plane'] for m in 'gq']
               for n,mesh in [(256,'base'),(512,'fine')]}
    with np.load(base/'ddo133_gravity_refine_1754134/products/planes.npz') as z:
        grids[1024]=[z[m] for m in 'gq']
    tri=selection(*GROUPS['broad'])
    use=R>1.
    r=R[use]
    assert len(tri)==20 and len(r)==10
    C=bends(tri,10**np.eye(len(R))[use])
    assert np.linalg.matrix_rank(C,tol=1e-11)==len(r)-2
    rows,profiles,detail=[],[],[]
    for n,planes in grids.items():
        g,q=[radial(p,ring_grid(1024)[:,NATIVE],32/n) for p in planes]
        for angles in (256,1024):
            bar,mon=[x[:,::1024//angles].mean(-1) for x in (g,q)]
            qb=bends(tri,mon)
            for f in frozen:
                h=bar+family(f['family'],stars,float(f['ds']),float(f['dc']))
                gap=qb-bends(tri,h)
                peak=np.argmax(abs(gap))
                force=max(abs(np.log10(mon[use]/h[use])))
                if (n,angles)==(512,256):
                    np.testing.assert_allclose([force,abs(gap[peak])],
                        [float(f['max_force_dex']),float(f['max_bend_dex'])],rtol=0,atol=1e-11)
                rows.append(dict(n=n,angles=angles,family=f['family'],criterion=f['criterion'],
                    ds=f['ds'],dc=f['dc'],peak=label(tri[peak]),signed=gap[peak],force=force,
                    **{label(idx):val for idx,val in zip(tri,gap)}))
            b,y=bar[use]*M_PER_KPC/1e6,mon[use]*M_PER_KPC/1e6
            assert min(b)>0 and min(y)>0
            speed=solve(r,r*b,np.sqrt(r*y),True,True)[0]
            lower,upper,witness=exact_shape(r,b,y)
            if witness is not None:
                np.testing.assert_allclose(C.T@np.log10(witness/y),0,atol=1e-11)
            profiles.append(dict(n=n,angles=angles,speed_floor_kms=speed,
                                 lower_dex=lower,upper_dex=upper))
            for j,idx in enumerate(np.flatnonzero(use)):
                detail.append(dict(n=n,angles=angles,ring=RADII[idx],bar=bar[idx],qumond=mon[idx],
                     log_ratio=None if witness is None else np.log10(witness[j]/y[j])))
    out.mkdir()
    write_csv(out/'frozen.csv',rows)
    write_csv(out/'cost.csv',profiles)
    write_csv(out/'profiles.csv',detail)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
