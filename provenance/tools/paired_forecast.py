"""No-fit second-order response to the common cutoff-15 seed before the fine comparison."""
import numpy as np
from scipy.fft import irfftn, rfftn
from paired_harmonics import (H0,L,OMEGA,A0,axes,lift,shells,average,
                             norm,compare,write)
from qumond_parent_force import spectral_gap
from paired_mode_reference import predict


def low_modes(f, n, *, source_average):
    """Transfer resolved coefficients from m to n without folding.

    Inputs are point values at m cell centres, or averages over m cells.
    Retain only the sphere excluding the output Nyquist planes.
    """
    m=len(f)
    assert f.shape==(m,)*3 and m>=n and not n%2 and not m%2
    j=np.rint(np.fft.fftfreq(n)*n).astype(int)
    idx=np.where((shells(n)>0)&(shells(n)<=(n//2-1)**2))
    v=np.array([j[i] for i in idx])
    gain=np.prod(np.sinc(v/n),0)*np.exp(1j*np.pi*v.sum(0)*(1/n-1/m))
    if source_average:
        gain/=np.prod(np.sinc(v/m),0)
    z=np.zeros((n,)*3,complex)
    z[idx]=f[tuple(v)]*gain
    return z


def check_window():
    for m,n in [(64,32),(128,32),(128,64)]:
        j=np.array([3,-7,5])
        def wave(N,average):
            phase=sum(k*(x+.5)/N for k,x in zip(j,np.ogrid[:N,:N,:N]))
            return np.sin(2*np.pi*phase+.543)*(np.prod(np.sinc(j/N)) if average else 1.)
        for src in (True,False):
            f=np.fft.fftn(wave(m,src),norm="forward")
            g=low_modes(f,n,source_average=src)
            np.testing.assert_allclose(g,np.fft.fftn(wave(n,True),norm="forward"),atol=2e-15)
        np.testing.assert_allclose(average(wave(m,True),n),wave(n,True),atol=2e-14)


def response(rho,clock,m):
    a=clock[0,1]
    seconds=(clock[-1,3]-clock[0,3])/H0
    assert 8.246<seconds/(365.25*86400.e6)<8.247
    d=lift(rho,m,15)
    k=axes(m)
    k2=sum(u*u for u in k)
    k2[0,0,0]=1.
    k0=2*np.pi/(a*L)
    phi=1j*(1.5*H0**2*OMEGA/a**3/k0)*d/k2
    g=np.stack([irfftn(phi*u,norm="forward") for u in k],-1)
    del phi,k2
    density=1+irfftn(d,norm="forward")
    del d
    assert np.min(density)>0.
    extra=spectral_gap(g,A0)
    del g
    rhs=sum(u*rfftn(density*extra[...,i],norm="forward") for i,u in enumerate(k))
    del density,extra
    rhs*=-.5*seconds**2*1j*k0
    rhs[m//2,:,:]=rhs[:,m//2,:]=rhs[:,:,m//2]=0.
    f=np.fft.fftn(irfftn(rhs,norm="forward"),norm="forward")
    del rhs
    # The product creates short waves. Calculate both the unaliased
    # projection and the actual block averages of its resolved interpolant.
    vals={n:low_modes(f,n,source_average=False) for n in (32,64)}
    j=np.fft.fftfreq(m)
    for u in (j[:,None,None],j[None,:,None],j[None,None,:]):
        f*=np.sinc(u)
    field=np.fft.ifftn(f,norm="forward")
    assert np.max(np.abs(field.imag))<1.e-15
    for n in (32,64):
        folded=np.fft.fftn(average(field.real,n),norm="forward")
        np.testing.assert_allclose(low_modes(f,n,source_average=True),vals[n],rtol=1.e-11,atol=5e-19)
        yield n,vals[n],folded


def main():
    if not __debug__:
        raise ValueError("Assertions required")
    check_window()
    with np.load("extended_64.npz") as src:
        rho=src["initial"]
        clock=src["clock"]
    assert rho.shape==(64,64,64) and clock.shape==(69,4)
    assert np.all(np.diff(clock,axis=0)>0) and abs(1/clock[-1,1]-47.88733)<1.e-6
    result={}
    checks=[]
    for m in (128,256):
        # Compare the two Fourier implementations before measuring new bands.
        reference=predict(rho,clock,m,cutoff=15)
        for n,p,b in response(rho,clock,m):
            if n==32:
                np.testing.assert_allclose(p,reference,rtol=2.e-10,atol=5.e-17)
                print("Full and real FFT, relative distance",m,n,norm(reference-p)/norm(p),flush=True)
            sph=shells(n)
            v=(sph>0)&(sph<=(n//2-1)**2)
            result[f"clean{m}_{n}"]=p[v]
            result[f"fold{m}_{n}"]=b[v]
            for lo,hi in ((0,7),(7,15),(15,23),(23,31),(15,31)):
                if hi>=n//2:
                    continue
                keep=(sph[v]>lo**2)&(sph[v]<=hi**2)
                ref=p[v][keep]
                row=dict(mesh=m,window=n,lo=lo,hi=hi,count=int(sum(keep)),power_norm=norm(ref),
                         folding=compare(b[v][keep],ref)["relative"])
                row["mesh_change"]=compare(result[f"clean128_{n}"][keep],ref)["relative"]
                row["folded_change"]=compare(result[f"fold128_{n}"][keep],b[v][keep])["relative"]
                checks.append(row)
    write("forecast.csv",checks)
    np.savez_compressed("forecast.npz",clock=clock,**result)
    print("Checked",len(checks),"shells, projections at 128 and 256 and volume averages at 32 and 64.")


if __name__=="__main__":
    main()
