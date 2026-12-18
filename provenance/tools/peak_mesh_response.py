"""Vary only the periodic solver lattice, keeping common input and output modes."""
from pathlib import Path
import json
import numpy as np
from scipy.fft import rfftn,irfftn
from peak_uniform_force import forces
from peak_inner_increment import compare
from peak_gas_projection import split


def transfer(x,n,cut):
    # Align sample zero on all grids. Drop Nyquist planes on both sides.
    old=len(x)
    assert x.shape==(old,)*3 and 0<cut<=min(n,old)//2
    spec=rfftn(x,norm='forward')
    result=np.zeros((n,n,n//2+1),complex)
    idx=np.arange(1-cut,cut)
    result[np.ix_(idx%n,idx%n,np.arange(cut))]=spec[np.ix_(idx%old,idx%old,np.arange(cut))]
    del spec
    return irfftn(result,norm='forward')


def test():
    def wave(n):
        i,j,k=np.indices((n,)*3)
        return 2+np.sin(2*np.pi*(3*i-2*j+k)/n)+.3*np.cos(2*np.pi*(i+j-3*k)/n)
    for n in (8,12,16):
        src=wave(8)+(-1.)**np.indices((8,)*3)[0]
        y=transfer(src,n,4)
        np.testing.assert_allclose(y,wave(n),rtol=0,atol=1e-14)
        np.testing.assert_allclose(transfer(y,8,4),wave(8),rtol=0,atol=1e-14)


def newton(source):
    n=len(source)
    k=-4*n**2*np.sin(np.pi*np.arange(n)/n)**2
    lap=k[:,None,None]+k[None,:,None]+k[None,None,:n//2+1]
    lap[0,0,0]=1
    spec=rfftn(source)/lap
    spec[0,0,0]=0
    phi=irfftn(spec)
    del spec,lap
    rec=sum(np.roll(phi,1,i)+np.roll(phi,-1,i)-2*phi for i in range(3))*n**2
    residual=np.linalg.norm(rec-source)/np.linalg.norm(source)
    assert residual<1e-9
    return phi,residual


def analyse(centre,unit,meta,delta,dm):
    test()
    n0=256
    factor=1.5*meta['omega_m']*meta['aexp']
    fgas=meta['gas_mass_code']
    off=np.indices((5,)*3).reshape(3,-1)-2
    d2=(off**2).sum(0)
    ix=tuple((centre[:,None]+off)%n0)
    out={}
    prev={}
    for n in (256,384,512):
        def sample(v):
            return transfer(v,n0,128)[ix]*unit
        gas=transfer(delta,n,128)
        gas-=gas.mean()
        minimum_gas=float((1+gas.min())*fgas)
        assert minimum_gas>0
        gas*=factor*fgas
        total=transfer(dm,n,128)
        total-=total.mean()
        min_dm=float(1-fgas+total.min())
        total*=factor
        total+=gas
        min_total=float(1+total.min()/factor)
        phi,el=newton(total)
        del total
        l=np.array([sample((np.roll(phi,1,i)-np.roll(phi,-1,i))*(n/2)) for i in range(3)])
        del phi
        gn,gq,en,eq=forces(gas,1.2e-10/unit)
        b,q=[np.array([sample(x) for x in field]) for field in (gn,gq)]
        del gas,gn,gq
        item=out[n]=dict(min_density=[minimum_gas,min_dm,min_total],
                         poisson_errors=[el,en,eq],apertures={})
        for k in (1,4):
            def relative(x):
                v=x[:,d2<=k]
                return v-v.mean(axis=1,keepdims=True)
            bb,ll,qq=map(relative,(b,l,q))
            fit=compare(ll,qq)
            row=item['apertures'][k]=dict(cells=ll.shape[1],fit=fit,gas_split=split(bb,ll,qq,fit))
            if k in prev:
                row['relative_change_from_previous']={label:np.linalg.norm(x-y)/np.linalg.norm(x)
                    for label,x,y in zip(('b','l','q'),(bb,ll,qq),prev[k])}
            prev[k]=(bb,ll,qq)
        Path('mesh.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
