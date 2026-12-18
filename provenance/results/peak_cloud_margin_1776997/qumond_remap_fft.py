"""Uniform periodic finite differences with the composite solver's face convention."""
from pathlib import Path
import json
import numpy as np
from qumond_remap_source import solver


def owner(rows,n):
    ids=np.full((n,n,n),-1,dtype=np.int32)
    for i,row in enumerate(rows):
        h=row[5]*n
        corner=row[2:5]*n-h/2
        if h!=int(h) or not np.all(corner==corner.astype(int)):
            raise ValueError("Non-dyadic source")
        ids[tuple(slice(int(x),int(x+h)) for x in corner)]=i
    np.testing.assert_array_equal(np.bincount(ids.ravel()),(rows[:,5]*n)**3)
    return ids


def uniform(rho,coeff,a0):
    n=len(rho)
    k=-4*n*n*np.sin(np.pi*np.fft.fftfreq(n))**2
    lap=k[:,None,None]+k[None,:,None]+k[None,None,:n//2+1]
    lap[0,0,0]=1
    def poisson(rhs):
        q=np.fft.rfftn(rhs)/lap
        q[0,0,0]=0
        return np.fft.irfftn(q)
    def grad(phi):
        return [(np.roll(phi,-1,i)-np.roll(phi,1,i))*(n/2) for i in range(3)]
    rhs=coeff*(rho-rho.mean())
    pn=poisson(rhs)
    gn=grad(pn)
    for i in range(3):
        normal=(np.roll(pn,-1,i)-pn)*n
        square=normal**2
        for j in range(3):
            if j!=i:
                square+=((gn[j]+np.roll(gn[j],-1,i))*.5)**2
        mag=np.sqrt(square)
        denom=np.sqrt(square+4*a0*mag)+mag
        flux=np.divide(2*a0*normal,denom,out=np.zeros_like(normal),where=denom>0)
        rhs+=(flux-np.roll(flux,1,i))*n
    return gn,grad(poisson(rhs))


def project(rows,n,coeff,a0):
    ids=owner(rows,n)
    counts=(rows[:,5]*n)**3
    return np.array([[-np.bincount(ids.ravel(),weights=g.ravel())/counts for g in vector]
                     for vector in uniform(rows[ids,6],coeff,a0)]).transpose(0,2,1)


def evaluate(name,step):
    data=[]
    for j in (1,2):
        path=Path(name)/f"composite_epoch_{3*step+j:05d}_leaf.tsv"
        with path.open() as f:
            coeff,a0,*ext=map(float,next(f).split()[2:])
            if any(ext):
                raise ValueError("Unexpected external field")
        data.append(np.loadtxt(path))
    c,f=sorted(data,key=len)
    # Map every fine centre to its parent in the complete coarse partition.
    index=owner(c,32)[tuple((f[:,2:5]*32).astype(int).T)]
    v=c[:,5]**3
    wf=f[:,5]**3
    np.testing.assert_array_equal(np.bincount(index,weights=wf),v)
    coarse=solver(c,coeff,a0)(c[:,6])[0]
    field=solver(f,coeff,a0)(c[index,6])[0]
    fine=np.array([[np.bincount(index,weights=wf*g)/v for g in vector.T] for vector in field]).transpose(0,2,1)
    refs=[project(c,n,coeff,a0) for n in (32,64,128)]
    def norm(x):
        return np.sqrt((x*x*v[None,:,None]).sum(axis=(1,2)))
    scale=norm(refs[-1])
    errors=[]
    for n,ref in zip((32,64,128),refs):
        errors.append(dict(n=n,coarse=(norm(coarse-ref)/scale).tolist(),
                           fine=(norm(fine-ref)/scale).tolist()))
    return dict(step=step,errors=errors,reference_shifts=[(norm(a-b)/scale).tolist()
                for a,b in zip(refs[:-1],refs[1:])])


if __name__=="__main__":
    # Cross-check both operators on an asymmetric uniform source before reading AMR.
    n=8
    cells=np.indices((n,n,n)).reshape(3,-1).T
    rows=np.zeros((n**3,13))
    rows[:,1]=3
    rows[:,2:5]=(cells+.5)/n
    rows[:,5]=1/n
    rows[:,6]=np.random.default_rng(434).uniform(.1,3.,len(rows))
    np.testing.assert_allclose(project(rows,n,.03,3.26),solver(rows,.03,3.26)(rows[:,6])[0],
                               atol=1.e-12,rtol=1.e-10)
    print(json.dumps({name:[evaluate(name,k) for k in range(3)] for name in ("off","on")},
                     indent=2,allow_nan=False))
