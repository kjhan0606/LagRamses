"""Two periodic QUMOND operators on coincident samples of a fixed positive source."""
import csv
import json
from pathlib import Path
import resource

import numpy as np
from scipy.fft import rfftn, irfftn
from peak_z9_gravity import fields, internal, alignment, sphere, forces, N, EPOCH


def log(*args):
    with open("progress.txt","a") as f:
        print(*args,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,file=f,flush=True)


def density(raw, factor, width):
    # Periodic convolution of the lattice masses with a separable,
    # sampled Gaussian. Put parent centres at nodes index * factor.
    n = N*factor
    j = np.arange(n)
    bell = np.exp(-.5*(np.minimum(j,n-j)/(width*factor))**2)
    bell /= bell.sum()
    kernel = np.fft.fft(bell).real
    rho = np.zeros((n,n,n))
    rho[::factor,::factor,::factor] = raw*factor**3
    spec = rfftn(rho)
    del rho
    spec *= kernel[:,None,None]
    spec *= kernel[None,:,None]
    spec *= kernel[None,None,:n//2+1]
    out = irfftn(spec,overwrite_x=True)
    np.testing.assert_allclose(out.mean(),raw.mean(),atol=1.e-12,rtol=0)
    assert out.min()>0
    return out


def waves(n):
    k = np.fft.fftfreq(n)*2*np.pi*n
    k[n//2] = 0.
    modes = (k[:,None,None],k[None,:,None],k[None,None,:n//2+1])
    norm = sum(q*q for q in modes)
    norm[norm==0] = np.inf
    return modes,norm


def longitudinal(components,modes,norm):
    # Helmholtz projection in a periodic volume. Set the DC mode and
    # all self-conjugate first derivatives on Nyquist planes to zero.
    dot = None
    for v,k in zip(components,modes,strict=True):
        term = rfftn(v)
        term *= k
        if dot is None:
            dot = term
        else:
            dot += term
    del term
    dot /= norm
    return np.stack([irfftn(dot*k,overwrite_x=True) for k in modes])


def boost(mag,a0):
    return .5+np.sqrt(.25+np.divide(a0,mag,out=np.zeros_like(mag),where=mag>0))


def spectral(rhs,a0):
    modes,norm = waves(len(rhs))
    pot = rfftn(rhs)
    pot /= norm
    pot *= 1j
    gn = np.stack([irfftn(pot*k,overwrite_x=True) for k in modes])
    del pot
    mag = np.sqrt(np.einsum("i...,i...->...",gn,gn))
    nu = boost(mag,a0)
    del mag
    gq = longitudinal((v*nu for v in gn),modes,norm)
    return gn,gq


def test():
    u = np.arange(32)*2*np.pi/32
    x,y,z = np.meshgrid(u,u,u,indexing="ij")
    mode = x+2*y-2*z
    gn,gq = spectral(np.cos(mode),.2)
    truth = -np.array([1,2,-2])[:,None,None,None]*np.sin(mode)/(18*np.pi)
    np.testing.assert_allclose(gn,truth,atol=1.e-14)
    # A 1D wave has a purely longitudinal algebraic field.
    gn,gq = spectral(np.cos(x+.05),.2)
    np.testing.assert_allclose(gq,gn*boost(np.linalg.norm(gn,axis=0),.2),atol=1.e-12)
    curl = np.stack((np.sin(y),np.sin(z),np.sin(x)))
    np.testing.assert_allclose(longitudinal(curl,*waves(32)),0.,atol=1.e-13)


def sample(gn,gq,step):
    return [v[:,::step,::step,::step].copy()*scale for v in (gn,gq)]


def measure(source,solver,n,gn,gq):
    for rank in range(1,57):
        prior = reference["sites"][str(rank)]
        centre = np.array(prior["xyz"])
        for j,r in enumerate((2,4)):
            dx = sphere(r)
            ix = tuple(((centre+dx)%N).T)
            m = raw[ix]
            w = m/m.sum()
            a,b = (g[(slice(None),)+ix].T for g in (gn,gq))
            pair = alignment(m,a,b)
            aa,bb = (internal(m,dx,t)["inward"] for t in (a,b))
            alg = a*boost(np.linalg.norm(a,axis=1),1.2e-10)[:,None]
            def power(t):
                return w@np.sum((t-w@t)**2,axis=1)
            diff = np.sqrt(power(alg-b)/power(b))
            if source==0:
                old = prior["q"][j]["qumond"]
                for k in pair:
                    np.testing.assert_allclose(pair[k],old[k],rtol=1.e-9,atol=1.e-12)
            rows.append(dict(sigma=source,solver=solver,n=n,rank=rank,r=r,an=aa,aq=bb,
                             ratio=bb/aa if aa>0 else None,algebraic=diff,**pair))


test()
reference = json.loads(Path("prior.json").read_text())
raw,original,meta = fields("q",EPOCH)
np.testing.assert_allclose(raw.mean(),1.,atol=1.e-6,rtol=0.)
info = json.loads(Path("q/summary.json").read_text())["saved"]
scale = meta["scale"]
a0 = meta["a0_code"]
factor = 1.5*info["omega_m"]*info["aexp"]*info["gas_mass_code"]
rows = []
measure(0,"volume",N,original["gas"],original["qumond"])
del original
log("replay",meta["native"])
report = dict(native=meta["native"],cases=[])
for sigma in (1.5,2.5):
    for step in (1,2):
        n = N*step
        source = density(raw,step,sigma)
        if step==1:
            common = source.copy()
        diff = np.max(abs(source[::step,::step,::step]-common))
        assert diff/common.max()<2.e-11
        source -= source.mean()
        source *= factor
        log(sigma,n,"density")
        gn,gq,en,eq = forces(source,a0)
        measure(sigma,"volume",n,*sample(gn,gq,step))
        del gn,gq
        log(sigma,n,"volume")
        gn,gq = spectral(source,a0)
        measure(sigma,"fourier",n,*sample(gn,gq,step))
        del gn,gq,source
        log(sigma,n,"fourier")
        report["cases"].append(dict(sigma=sigma,n=n,density_error=diff/common.max(),poisson=[en,eq]))
assert len(rows)==1008
with open("measurements.csv","x") as f:
    out = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
print(json.dumps(report,indent=2,allow_nan=False))
