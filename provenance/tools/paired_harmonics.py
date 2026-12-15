"""Measure density growth off the seeded sphere in matched adiabatic gas runs."""
from pathlib import Path
import csv
import json
import sys

import numpy as np
from scipy.fft import irfftn, rfftn
from qumond_parent_force import spectral_gap

MPC = 3.085677581491367e22
H0 = float(np.float32(67.36))*1.e3/MPC
L = float(np.float32(25/.6736))*MPC
OMEGA = float(np.float32(.0493017))
A0 = 1.2e-10
BANDS = ((0,7),(7,10),(10,15),(7,15))
N = 32


def average(x, m):
    n=len(x)
    if n%m or x.shape!=(n,)*3:
        raise ValueError("Mismatched box")
    return x.reshape(m,n//m,m,n//m,m,n//m).mean((1,3,5))


def reconstruct(rows,n):
    """Cell keys are x + n*y + n*n*z. Require complete disjoint coverage."""
    if rows.shape!=(4544*(n//16)**3,5) or not np.isfinite(rows).all() or np.min(rows[:,3:])<=0:
        raise ValueError("Bad leaf record")
    rho=np.zeros((n,)*3)
    region=slice(3*n//8,5*n//8)
    for m in (n,2*n):
        mask=np.zeros((m,)*3,bool)
        inside=slice(3*m//8,5*m//8)
        mask[inside,inside,inside]=True
        if m==n:
            mask=~mask
        here=rows[rows[:,1]==m.bit_length()-1]
        here=here[np.argsort(here[:,2])]
        np.testing.assert_array_equal(here[:,2],np.flatnonzero(mask))
        if m==n:
            rho[mask]=here[:,3]
        else:
            rho[region,region,region]=average(here[:,3].reshape((m//4,)*3),n//4)
    np.testing.assert_allclose(rho.mean(),np.sum(rows[:,3]*8.**(-rows[:,1])),rtol=5.e-14,atol=0)
    return rho


def extract(path,n):
    if any(path.glob('output_*')) or any(path.glob('backup_*')):
        raise ValueError("Unexpected dumps")
    log=(path/"run.log").read_text()
    if ("Run completed" not in log or log.count('RAR_QUMOND_EVOLVE_END_V1')!=68 or
            'failed to converge' in log.lower() or '*** DIAG' in log):
        raise ValueError("Failed previous evolution")
    a=np.fromfile(path/"gas_base.bin","<f8").reshape(69,4105)
    if not np.isfinite(a).all() or not np.all(np.diff(a[:,1:4],axis=0)>0):
        raise ValueError("Invalid clocks")
    np.testing.assert_array_equal(a[:,0],np.arange(69))
    x=np.fromfile(path/"entropy.bin","<f8").reshape(-1,5)
    if set(x[:,0])!={0,68}:
        raise ValueError("Missing endpoints")
    rho=np.stack([reconstruct(x[x[:,0]==s],n) for s in (0,68)])
    for step,r in zip((0,68),rho):
        np.testing.assert_allclose(average(r,16).ravel(),a[step,9:],rtol=1.e-13,atol=0)
        np.testing.assert_allclose(r.mean(),1.,atol=5.e-12,rtol=0)
    return rho,a[:,:4]


def shells(n):
    k=np.rint(np.fft.fftfreq(n)*n).astype(int)
    return k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2


def modes(cube):
    d=cube/cube.mean()-1.
    f=np.fft.fftn(d,norm="forward")
    np.testing.assert_allclose(np.vdot(f,f).real,np.mean(d*d),rtol=2.e-13,atol=1.e-28)
    return f


def axes(n):
    j=np.rint(np.fft.fftfreq(n)*n)
    return np.arange(n//2+1)[None,None,:],j[None,:,None],j[:,None,None]


def lift(rho,m,cutoff):
    """Band-limited interpolant of initial cell averages, sampled at m³ cell centres."""
    n=len(rho)
    if n<=2*cutoff or m<=2*cutoff:
        raise ValueError("Nyquist leakage")
    j=np.rint(np.fft.fftfreq(n)*n).astype(int)
    z,y,x=np.where(shells(n)<=cutoff**2)
    v=np.stack((j[z],j[y],j[x]))
    c=modes(rho)[z,y,x]
    c=c*np.exp(1j*np.pi*v.sum(0)*(1./m-1./n))/np.prod(np.sinc(v/n),axis=0)
    result=np.zeros((m,m,m//2+1),complex)
    keep=v[2]>=0
    result[tuple(v[:,keep])]=c[keep]
    result[0,0,0]=0.
    return result


def force_prediction(rho,m,a,seconds,cutoff=7,a0=A0):
    """Leading proper-time Taylor term. No fit to evolved densities."""
    d=lift(rho,m,cutoff)
    k=axes(m)
    k2=sum(u*u for u in k)
    k2[0,0,0]=1
    k0=2*np.pi/(a*L)
    phi=1j*(1.5*H0**2*OMEGA/a**3/k0)*d/k2
    g=np.stack([irfftn(phi*u,norm="forward") for u in k],-1)
    # Project the extra flux before multiplying by (1+delta).
    extra=spectral_gap(g,a0)
    density=1+irfftn(d,norm="forward")
    if np.min(density)<=0:
        raise ValueError("Invalid reconstructed gas")
    div=sum(u*rfftn(density*extra[...,i],norm="forward") for i,u in enumerate(k))
    rhs=-.5*seconds**2*1j*k0*div
    # Only use low frequencies. Integrate over the common output cell,
    # without folding any unresolved short waves onto the measured modes.
    j=np.rint(np.fft.fftfreq(N)*N).astype(int)
    z,y,x=np.where(shells(N)<=15**2)
    v=np.stack((j[z],j[y],j[x]))
    keep=v[2]>=0
    gain=np.prod(np.sinc(v/N),0)*np.exp(1j*np.pi*v.sum(0)*(1./N-1./m))
    spec=np.zeros((N,N,N//2+1),complex)
    spec[tuple(v[:,keep])]=rhs[tuple(v[:,keep])]*gain[keep]
    return np.fft.fftn(irfftn(spec,norm="forward"),norm="forward")


def norm(f):
    return float(np.linalg.norm(f))


def compare(x,y):
    a,b=norm(x),norm(y)
    if min(a,b)<=0 or not np.isfinite([a,b]).all():
        raise ValueError("Singular comparison")
    return dict(norm=a,reference=b,relative=norm(x-y)/b,cosine=float(np.vdot(x,y).real/(a*b)))


def write(name,rows):
    with open(name,"x") as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run(entries,cutoff):
    fields={}
    spectra=[]
    checks=[]
    meta={}
    j2=shells(N)
    shared=None
    for seed,n,path in entries:
        print(seed,n,path,flush=True)
        (ni,nf),clock=extract(path/"newtonian/run",n)
        (qi,qf),other=extract(path/"qumond/run",n)
        np.testing.assert_array_equal(clock,other)
        np.testing.assert_array_equal(ni,qi)
        if shared is None:
            shared=clock
        np.testing.assert_allclose(clock,shared,rtol=1.e-12,atol=0)
        seconds=(clock[-1,3]-clock[0,3])/H0
        if not 7.7<seconds/(365.25*86400.e6)<9:
            raise ValueError("Unexpected duration")
        meta.update(initial_a=clock[0,1],final_a=clock[-1,1],final_z=1/clock[-1,1]-1,
                    proper_Myr=seconds/(365.25*86400.e6),initial_cutoff=cutoff)
        out={}
        for name,cube in (("initial",ni),("newtonian",nf),("qumond",qf)):
            out[name]=modes(average(cube,N))
        out["difference"]=out["qumond"]-out["newtonian"]
        if n==64:
            for m in (64,128):
                out[f"taylor{m}"]=force_prediction(ni,m,clock[0,1],seconds,cutoff)
        fields[seed,n]=out
        np.savez_compressed(f"{seed}_{n}.npz",initial=ni,newtonian=nf,qumond=qf,clock=clock)
        for lo,hi in BANDS:
            mask=(j2>lo**2)&(j2<=hi**2)
            d=out["difference"][mask]
            ni0=out["initial"][mask]
            ng=out["newtonian"][mask]-ni0
            qg=out["qumond"][mask]-ni0
            spectra.append(dict(seed=seed,base=n,band=f"{lo}_{hi}",modes=int(mask.sum()),
                                initial=norm(ni0),newtonian=norm(out["newtonian"][mask]),
                                qumond=norm(out["qumond"][mask]),growth_N=norm(ng),
                                growth_Q=norm(qg),difference=norm(d),newtonian_growth_over_gap=norm(ng)/norm(d),
                                gap_over_long=norm(d)/norm(out["difference"][(j2>0)&(j2<=49)])))
    for lo,hi in BANDS:
        mask=(j2>lo**2)&(j2<=hi**2)
        def check(label,variant,x,y):
            checks.append(dict(label=label,variant=variant,band=f"{lo}_{hi}",**compare(x[mask],y[mask])))
        for seed in sorted({key[0] for key in fields}):
            f=fields[seed,64]
            check("grid_32_over_64",seed,fields[seed,32]["difference"],f["difference"])
            check("taylor_grid_64_over_128",seed,f["taylor64"],f["taylor128"])
            check("taylor_over_gap",seed,f["taylor128"],f["difference"])
        if ("dense",64) in fields and ("archive",64) in fields:
            for n in (32,64):
                check("transfer",n,fields["archive",n]["difference"],fields["dense",n]["difference"])
    write("amplitudes.csv",spectra)
    write("contrasts.csv",checks)
    Path("clock.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=Path(sys.argv[1])
    runs=[]
    for level in (5,6):
        sub=p/str(level)
        runs.extend([("archive",2**level,Path((sub/"prior.txt").read_text().strip())),("dense",2**level,sub)])
    run(runs,7)
