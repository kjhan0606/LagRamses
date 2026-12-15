"""Subdivide a fixed surface density and refine both periodic Poisson solves."""
from pathlib import Path
import os,sys
import numpy as np
from scipy import fft
from ddo133_field import (STEP,HEIGHTS,UNIT_DENSITY,KPC_CM,MSUN_G,A0_CGS,
                          UNITS_TIME_S,volume,write_csv)
from analyze_qumond_spherical_reference import FOURPI,simple_nu_excess_factor
from ddo133_mass import TASKS

workers=int(os.environ["SLURM_CPUS_PER_TASK"])
box=32.
length=box*KPC_CM
a0=A0_CGS*UNITS_TIME_S**2/length

def source(stars,gas,n):
    if n<=512:
        return volume(stars,gas,box,n)
    assert n==1024 and STEP==box/512 and gas.shape==stars.shape==(512,512)
    dx=box/n
    mass=UNIT_DENSITY*(dx*KPC_CM)**3/MSUN_G
    z=(np.abs(np.arange(n)+.5-n/2)-.5)*dx
    rho=np.zeros((n,n,n))
    for layer,h in zip((stars,gas),HEIGHTS,strict=True):
        xy=np.repeat(np.repeat(layer.T,2,axis=0),2,axis=1)/4
        np.testing.assert_array_equal(xy.reshape(512,2,512,2).sum((1,3)),layer.T)
        frac=np.exp(-z/h)*(-.5*np.expm1(-dx/h))
        for i in range(0,n,8):
            rho[i:i+8]+=xy[i:i+8,:,None]*(frac/mass)
    np.testing.assert_allclose(rho.sum()*mass,stars.sum()+gas.sum(),rtol=2e-12)
    return rho

def poisson(rho):
    n=len(rho)
    hat=fft.rfftn(rho,workers=workers)
    hat[0,0,0]=0
    a=np.cos(2*np.pi*np.arange(n)/n)
    for i in range(0,n,8):
        eig=2*(a[i:i+8,None,None]+a[None,:,None]+a[None,None,:n//2+1]-3)
        if not i:
            eig[0,0,0]=1
        hat[i:i+8]*=(FOURPI/n**2)/eig
    return fft.irfftn(hat,s=rho.shape,workers=workers,overwrite_x=True)

def force(phi,i):
    n=len(phi)
    s=np.take(phi,np.arange(i-2,i+10),axis=0,mode="wrap")
    a=s[2:-2]
    out=[(2*n/3)*(s[1:-3]-s[3:-1])-(n/12)*(s[:-4]-s[4:])]
    for ax in (1,2):
        out.append((2*n/3)*(np.roll(a,1,ax)-np.roll(a,-1,ax))-
                   (n/12)*(np.roll(a,2,ax)-np.roll(a,-2,ax)))
    return np.array(out)

def solve(stars,gas,n):
    rho=source(stars,gas,n)
    phi=poisson(rho)
    print(n,"Newtonian solved",flush=True)
    fac=length/(100*UNITS_TIME_S**2)
    plane=np.empty((2,n,n))
    flux=np.empty((3,n,n,n))
    for i in range(0,n,8):
        g=force(phi,i)
        plane[:,i:i+8]=g[:2,:,:,n//2-1:n//2+1].mean(axis=3)*fac
        flux[:,i:i+8]=g*simple_nu_excess_factor(np.sqrt((g*g).sum(0)),a0)
    del phi
    for i in range(0,n,8):
        f=np.take(flux[0],np.arange(i-1,i+9),axis=0,mode="wrap")
        div=f[2:]-f[:-2]
        for ax in (1,2):
            t=flux[ax,i:i+8]
            div+=np.roll(t,-1,ax)-np.roll(t,1,ax)
        rho[i:i+8]-=div*(n/(2*FOURPI))
    del flux
    phi=poisson(rho)
    del rho
    print(n,"QUMOND solved",flush=True)
    q=np.empty_like(plane)
    for i in range(0,n,8):
        q[:,i:i+8]=force(phi,i)[:2,:,:,n//2-1:n//2+1].mean(axis=3)*fac
    sl=slice(n//2-5*n//32,n//2+5*n//32)
    return {k:a[:,sl,sl].copy() for k,a in zip(("g","q"),(plane,q))}

if __name__=="__main__":
    out=Path("products")
    out.mkdir()
    with np.load("provenance/results/ddo133_maps_1753106/products/p3_20.npz") as data:
        stars=data["extended"]*(TASKS[5][0]/.5)
        gas=data["robust"]
    checks=[]
    with np.load(Path(sys.argv[1])/"ddo133_mass_1753409_5/products/planes.npz") as old:
        np.testing.assert_allclose(stars.sum(),old["extended_mass"],rtol=1.e-13)
        for n,key in ((256,"base"),(512,"fine"),(1024,"ultra")):
            fields=solve(stars,gas,n)
            for k,z in fields.items():
                assert np.isfinite(z).all()
                err=None
                if n<1024:
                    ref=old[f"extended_robust_{key}_{k}_plane"]
                    err=np.max(abs(z-ref))/np.max(abs(ref))
                    if err>1.e-9:
                        raise ValueError((n,k,err))
                print(n,k,err,flush=True)
                checks.append(dict(n=n,component=k,relative_peak_error=err,max_abs_ms2=np.max(abs(z))))
    np.savez_compressed(out/"planes.npz",extended_mass=stars.sum(),g=fields["g"],q=fields["q"])
    write_csv(out/"checks.csv",checks)
